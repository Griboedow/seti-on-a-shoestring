"""Illustrative sensitivity for a specified two-response population only."""
import json
import numpy as np
import pandas as pd
from metadata import ROOT
from injections import inject,prepared,AMPLITUDES,STEP
from detect import search
from inference import data


def main():
    rec=pd.read_csv(ROOT/'recovery.csv')
    sample=pd.read_csv(ROOT/'injected.csv.gz')
    h=sample[sample.repeat].copy()
    h['both_high']=h.both_high.astype(float)
    obs=json.loads((ROOT/'holdout_test.json').read_text())
    assert obs['high_pairs']==0
    rng=np.random.default_rng(12877)
    rows=[]
    for r in rec.itertuples():
        tab=h[(h.amplitude==r.amplitude)&(h.width_min==r.width_min)]
        rate=tab.groupby('source_id').both_high.mean().to_numpy()
        draw=rng.choice(rate,(20000,len(rate)),replace=True).mean(axis=1)
        lo,hi=np.quantile(draw,[.025,.975])
        target=1.-.05**(1./r.usable_with_repeat)
        value=target/rate.mean() if rate.mean()>0 else np.nan
        rows.append(dict(width_min=r.width_min,amplitude=r.amplitude,systems=r.usable_with_repeat,
                         mean_efficiency=rate.mean(),system_boot_low=lo,system_boot_high=hi,
                         illustrative_95_fraction=value,using_boot_low=target/lo if lo>0 else np.nan))
    tab=pd.DataFrame(rows)
    tab.to_csv(ROOT/'sensitivity.csv',index=False,float_format='%.8g')
    print(tab.round(4).to_string(index=False))
    # Verify the accelerated local-injection method against an exact search
    # of entire light curves, keeping the same pre-injection sector floors.
    a=data('discovery')
    rows=a[a.usable].sample(5,random_state=888)
    tested=0
    for r in rows.itertuples():
        info=prepared(r)
        d,good,noise,_,_=info
        for width in (3,5):
            center=r.tc+rng.uniform(-.5,.5)*STEP
            ans=inject(info,center,width)
            xx=(d['time']-center)/STEP
            shape=np.nan_to_num(np.clip(np.minimum(xx+.5,width/2)-np.maximum(xx-.5,-width/2),0.,1.))
            for j in (0,2):
                new=d.copy()
                for k in ('sap','pdc'):new[k]=d[k]+shape*AMPLITUDES[j]*noise[k]
                peaks=search(new,good,noise,signs=(1,))[1]
                ind=int(peaks[0,0])
                t=d['time'][ind]
                expected=t if abs(t-center)<=1.01*STEP and shape[ind]>0 else np.nan
                assert np.isclose(ans[j][0],expected,atol=1e-10,rtol=0,equal_nan=True)
                tested+=1
    print('Exact full-sector checks passed',tested)


if __name__=='__main__':main()
