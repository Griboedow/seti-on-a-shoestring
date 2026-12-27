"""Positions and frozen K2 times against independent Gaia eclipse models."""
import sys
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.time import Time
import astropy.units as u
from archive import ROOT, SCR

LB = 1.550519768e-8


def compare(k,g,north):
    left = SkyCoord(k.ra.values,k.dec.values+north/60,unit='deg')
    right = SkyCoord(g.ra.values,g.dec.values,unit='deg')
    i,j,sep,_ = search_around_sky(left,right,30*u.arcsec)
    a = k.iloc[i].reset_index(drop=True)
    b = g.iloc[j].reset_index(drop=True)
    epoch = Time(2454833.,a.tce_time0bk.values,format='jd',scale='tdb').tcb
    dt = (epoch.jd1-2455197.5)+epoch.jd2-b.reference_time
    p = (1-LB)/b.frequency
    factors = np.array([.5,1.,2.])
    raw = p/a.tce_period
    ratio = factors[np.abs(raw.values[:,None]/factors-1).argmin(axis=1)]
    err = raw/ratio-1
    phase = dt*b.frequency
    eclipses = b[['derived_primary_ecl_phase','derived_secondary_ecl_phase']].to_numpy()
    dist = np.abs((phase.values[:,None]-eclipses+.5)%1-.5)
    which = np.where(np.nan_to_num(dist,nan=2).argmin(axis=1)==0,'primary','secondary')
    result = a[['rowid','epicid','training_label','roll']].assign(source_id=b.source_id,
        north=north,arcsec=sep.arcsec,ratio=ratio,relerr=err,eclipse=which)
    for name,offset in [('pred',0.),('quarter',.25)]:
        diff = phase.values[:,None]+offset-eclipses
        distance = np.fmin.reduce(np.abs((diff+.5)%1-.5),axis=1)
        result[name+'_error'] = distance
        result[name] = (abs(err)<=.0005)&(distance<=.05)
    return result,b


def choose(pairs,g):
    candidates = pairs[pairs.pred & (pairs.north==0)].merge(g,on='source_id',validate='m:1')
    candidates = candidates.sort_values(['roll','arcsec','source_id','rowid'],ascending=[False,True,True,True])
    test = candidates[candidates.training_label=='J'].drop_duplicates('source_id').head(25)
    ctl = candidates[(candidates.training_label=='E')&(candidates.arcsec<=2)&
        candidates.g_median.between(13,17)].drop_duplicates('source_id').groupby('roll').head(5)
    return pd.concat([test,ctl]).drop_duplicates('source_id')


def main():
    pieces,near = [],[]
    d = pd.read_csv(ROOT/'k2.csv.gz')
    g = pd.read_csv(SCR/'models.csv')
    assert g.source_id.is_unique
    for north in [0,2]:
        part,sky = compare(d,g,north)
        pieces.append(part)
        near.append(sky)
    nearby = pd.concat(near).drop_duplicates('source_id').sort_values('source_id')
    p = pd.concat(pieces).sort_values(['rowid','north','arcsec'])
    nearby.to_csv(ROOT/'gaia.csv',index=False)
    p.to_csv(ROOT/'pairs.csv',index=False)
    print(p.groupby(['training_label','roll','north']).agg({'rowid':'nunique','pred':'sum','quarter':'sum'}))
    print(p[(p.training_label=='J')&p.pred].to_string(index=False),flush=True)
    a = choose(p,nearby)
    a[['rowid','source_id','eclipse','ra','dec']].to_csv(ROOT/'targets.csv',index=False)
    print(a[['epicid','rowid','training_label','roll','arcsec','ra','dec','g_median','frequency','frequency_error','global_ranking']].to_string(index=False),flush=True)
    if 'ztf' in sys.argv:
        sys.path.insert(0,str(ROOT.parents[1]/'blind'))
        from download import download
        download('../secondlook/k2',a.assign(field=a.source_id),58484,61200)


if __name__=='__main__':
    main()
