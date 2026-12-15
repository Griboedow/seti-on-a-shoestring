"""Check whether the ~24 MHz harmonic family recurs simultaneously in other beams.

Uses the complete hit arrays from prepare.py and scan epochs from search.py.
Offsets include the small time difference between recorder nodes. This is a
post-selection diagnostic, not an independent trial or transmitter localization.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
MIN_HZ,MAX_HZ=983974000.,983978000.
MAX_SECONDS=10.
MAX_HZ_ERROR=4.
MAX_RATE_ERROR=.017
FUNDAMENTAL_INDEX=41
HARMONICS=np.array([i for i in range(36,72) if i!=FUNDAMENTAL_INDEX])

def check_month(month,scans):
    with np.load(ROOT/f"hits{month}.npz") as hits:
        t=hits["tstart"]
        beam=hits["beam"].astype(int)
        f=hits["frequency"]*1.e6
        dr=hits["driftRate"]
        snr=hits["snr"]
        n=hits["numTimesteps"]
        steps=hits["driftSteps"]
        tsamp=hits["tsamp"]
        foff=hits["foff"]
    # seticore pads to a power of two before the tree search.
    predicted_rate=steps*foff*1.e6/((2.**np.ceil(np.log2(n))-1.)*tsamp)
    np.testing.assert_allclose(dr,predicted_rate,rtol=0.,atol=2.e-14)
    anchors=np.flatnonzero((n>21)&(f>MIN_HZ)&(f<MAX_HZ))
    order=np.argsort(f)
    sorted_hz=f[order]
    records=[]
    for k in anchors:
        pos=np.argmin(abs(t[k]-scans.mjd.values))
        scan=scans.index[pos]
        if abs(t[k]-scans.iloc[pos].mjd)>MAX_SECONDS/86400.:continue
        for h in HARMONICS:
            ratio=h/FUNDAMENTAL_INDEX
            # The prefilter cannot exclude a match at a different start time.
            p=f[k]*ratio
            width=MAX_HZ_ERROR+MAX_SECONDS*abs(dr[k])*ratio+1.e-5
            lo,hi=np.searchsorted(sorted_hz,[p-width,p+width])
            ii=order[lo:hi]
            use=((np.abs(t[ii]-t[k])<=MAX_SECONDS/86400.) &
                 (abs(dr[ii]-dr[k]*ratio)<MAX_RATE_ERROR) & (beam[ii]==beam[k]))
            for x in ii[use]:
                dt=86400.*(t[x]-t[k])
                offset=f[x]-(f[k]+dr[k]*dt)*ratio
                if abs(offset)<=MAX_HZ_ERROR:
                    records.append(dict(month=month,scan=scan,harmonic=h,beam=beam[k],
                        anchor_row=k,other_row=x,anchor_hz=f[k],other_hz=f[x],dt_s=dt,
                        offset_hz=offset,drift_error_hz_s=dr[x]-dr[k]*ratio,
                        anchor_drift_hz_s=dr[k],other_drift_hz_s=dr[x],
                        anchor_snr=snr[k],other_snr=snr[x]))
    return records

def main():
    scans=pd.read_csv(ROOT/"scans.csv").set_index("scan")
    raw=pd.DataFrame(sum([check_month(m,scans) for m in (11,12)],[]))
    raw.sort_values(["scan","harmonic","beam","anchor_row","other_row"]).to_csv(
        ROOT/"beam_check_rows.csv",index=False,float_format="%.13g")
    summary=raw.groupby(["scan","harmonic"]).agg(
        beams=("beam","nunique"),pairs=("beam","size"),median_offset_hz=("offset_hz","median"),
        median_drift_error_hz_s=("drift_error_hz_s","median"),anchor_hz=("anchor_hz","median"),
        other_hz=("other_hz","median"),max_abs_dt_s=("dt_s",lambda x:abs(x).max())).reset_index()
    summary=summary.join(scans[["utc","nbeam"]],on="scan")
    assert (summary.beams<=summary.nbeam).all()
    summary.to_csv(ROOT/"beam_check.csv",index=False,float_format="%.13g")
    print(summary.round(6).to_string(index=False))
    print("Pairs",len(raw),"unique scans",raw.scan.nunique())
if __name__=="__main__":main()
