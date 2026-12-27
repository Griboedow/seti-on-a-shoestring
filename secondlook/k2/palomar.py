"""Ask whether catalogued Gaia eclipses occur at the same phase at Palomar."""
from hashlib import sha256
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
from archive import ROOT,SCR

iers.conf.auto_download = False
PALOMAR = EarthLocation.from_geodetic(-116.863*u.deg,33.357*u.deg,1706*u.m)


def good(obs,t):
    obs = obs.loc[(obs.catflags==0)&(obs.magerr>0)&(obs.magerr<=.1)&obs.filtercode.isin(['zg','zr'])&
                  obs.mag.between(12.5,21,inclusive='neither')].copy()
    keep = []
    for _,g in obs.groupby('oid'):
        sep = np.hypot((g.ra.median()-t.ra)*np.cos(np.deg2rad(t.dec)),g.dec.median()-t.dec)*3600
        if sep<=1.5 and len(g)>=30:
            keep.append(g.assign(dm=g.mag-g.mag.median(),separation=sep))
    if not keep:
        return None
    d = pd.concat(keep).sort_values(['mjd','separation','oid']).drop_duplicates('expid')
    utc = Time(d.mjd.values+d.exptime.values/172800,format='mjd',scale='utc',location=PALOMAR)
    pos = SkyCoord(t.ra,t.dec,unit='deg')
    bj = utc.tdb+utc.light_travel_time(pos)
    elapsed = (bj.tcb.jd1-2455197.5)+bj.tcb.jd2-t.reference_time
    d['dt'] = elapsed
    d['source_id'] = t.source_id
    return d[['source_id','oid','filtercode','expid','mjd','dt','mag','dm']]


def assess(phase,dm,day,drift,limit,offset=0.,added=0.):
    # Average within date before the rank test. Counts refer to distinct dates.
    z = abs((phase-offset+.5)%1-.5)
    def by_day(mask):
        count = np.bincount(day[mask])
        summed = np.bincount(day[mask],weights=dm[mask])
        valid = np.flatnonzero(count)
        return valid,summed[valid]/count[valid]

    s,a = by_day(z<=.05)
    t,b = by_day(np.abs(z-.25)<=.05)
    a += added
    def diff(x,y):
        return x.mean()-y.mean() if len(x) and len(y) else np.nan
    mid = 59842
    first = diff(a[s<mid],b[t<mid])
    second = diff(a[s>=mid],b[t>=mid])
    p = mannwhitneyu(a,b,alternative='greater',method='asymptotic').pvalue if len(a) and len(b) else np.nan
    supported = (min(len(a),len(b))>=8 and min(sum(s<mid),sum(s>=mid))>=4 and
                 t.min()<mid<=t.max() and drift<=.05)
    passed = supported and first>0 and second>0 and p<=limit
    return dict(in_dates=len(a),quad_dates=len(b),early=sum(s<mid),late=sum(s>=mid),loss=diff(a,b),
                first=first,second=second,p=p,supported=supported,passed=passed)


def main():
    df = pd.read_csv(ROOT/'targets.csv').drop(columns=['ra','dec'])
    df = df.merge(pd.read_csv(ROOT/'gaia.csv'),on='source_id').merge(
        pd.read_csv(ROOT/'k2.csv.gz')[['rowid','epicid','training_label','roll']],on='rowid')
    limit = .05/max(1,sum(df.training_label=='J'))
    requests = pd.read_csv(ROOT/'ztf.csv').set_index('field')
    results,phot = [],[]
    for t in df.itertuples():
        path = SCR/f'{t.source_id}.csv'
        assert sha256(path.read_bytes()).hexdigest()==requests.loc[t.source_id,'sha256']
        obs = pd.read_csv(path)
        d = good(obs,t)
        if d is None:
            phase,dm,day = np.array([]),np.array([]),np.array([],int)
            drift = np.nan
        else:
            phot.append(d)
            center = getattr(t,f'derived_{t.eclipse}_ecl_phase')
            phase = d.dt.values*t.frequency-center
            dm = d.dm.values
            day = d.mjd.values.astype(int)
            drift = abs(d.dt.iloc[-1])*t.frequency_error
        args = (phase,dm,day,drift,limit)
        observed = assess(*args)
        control = assess(*args,offset=.25)
        inject = [assess(*args,offset=i/256,added=.1) for i in range(256)]
        results.append(dict(rowid=t.rowid,epicid=t.epicid,source_id=t.source_id,label=t.training_label,
             roll=t.roll,n=len(phase),drift=drift,threshold=limit,**observed,quarter_p=control['p'],
             quarter_pass=control['passed'],sampled=sum(i['supported'] for i in inject),
             recovered=sum(i['passed'] for i in inject)))
    pd.concat(phot).to_csv(ROOT/'photometry.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    out = pd.DataFrame(results)
    out.to_csv(ROOT/'ground.csv',index=False)
    print(out.round(6).to_string(index=False))


if __name__=='__main__':
    main()
