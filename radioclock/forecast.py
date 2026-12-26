"""Bounds on the rise from the W2 trough to the next W2 peak."""
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import get_body_barycentric, AltAz, EarthLocation, get_sun
from astropy.constants import c
from astropy.time import Time
from astropy.utils import iers
from astropy.utils.exceptions import AstropyWarning

HERE = Path(__file__).resolve().parent
RADIO = HERE.parent / 'heatfront/radio'
sys.path.insert(0,str(RADIO))
from measure import LOC
from orbit import bjd, clocks, cos_limits, feasible, intervals

iers.conf.auto_download = False
iers.conf.auto_max_age = None
SITE = EarthLocation.from_geodetic(-107.62*u.deg, 34.08*u.deg, 2100*u.m)


def times_to_utc(bjd_tdb):
    t = Time(bjd_tdb, format='jd', scale='tdb')
    for _ in range(3):
        dt = get_body_barycentric('earth', t).dot(LOC.cartesian)/c
        t = Time(bjd_tdb-dt.to_value(u.day), format='jd', scale='tdb')
    return t.utc


def schedule():
    ref = clocks()[0].iloc[0]
    start = Time('2027-01-01').tdb.jd
    epoch = ref.epoch + ref.period*(ref.combined_W2 + .5)
    n = np.floor((start-epoch)/ref.period) + np.arange(1184)
    trough = epoch + n*ref.period
    times = np.stack((trough,trough+ref.period*.5),axis=1)
    t = times_to_utc(times.ravel())
    frame = AltAz(obstime=t, location=SITE, pressure=0*u.hPa)
    loc = LOC.transform_to(frame)
    solar = get_sun(t).transform_to(frame).separation(loc).deg.reshape(-1,2)
    alt = loc.alt.deg.reshape(-1,2)
    iso = t.isot.reshape(-1,2)
    rows = []
    for m in range(1,13):
        good = np.array([a.startswith(f'2027-{m:02d}') and b.startswith(f'2027-{m:02d}')
                         for a,b in iso])
        good &= (alt.min(axis=1)>=30) & (solar.min(axis=1)>=35)
        if not good.any():
            continue
        i = np.where(good,alt.min(axis=1),-np.inf).argmax()
        rows.append(dict(month=m,trough_utc=iso[i,0],crest_utc=iso[i,1],
                         trough_bjd=times[i,0],crest_bjd=times[i,1],trough_alt=alt[i,0],
                         crest_alt=alt[i,1],min_sun=solar[i].min()))
    return pd.DataFrame(rows)


def datasets():
    raw = pd.read_csv(RADIO/'peaks.csv').set_index('map')
    ql = raw.loc[['ql1','ql2','ql3','ql4']]
    se = raw.loc[['ql1','se2','se3','ql4']]
    times = np.stack((bjd(ql.start_utc), bjd(ql.end_utc)),axis=1)
    for name, data, cal, noise in [('QL',ql,.1,4.),('SE',se,.1,4.),('wide',ql,.2,5.)]:
        low, high = intervals(data,cal,noise)
        yield name, times, low, high


def bound(clock, times, low, high, schedule, tolerance):
    _, _, lo, hi = cos_limits(clock,times)
    ok, cmin, cmax = feasible(lo,hi,low,high)
    if not ok.any():
        return []
    q = clock.loc[ok]
    cmin, cmax = cmin[ok,None], cmax[ok,None]
    # The intercept cancels. For each allowed clock the extrema of each
    # pairwise difference are at the endpoints of its feasible C interval.
    b = schedule[['trough_bjd','crest_bjd']].to_numpy().ravel()
    t = b[:,None] + np.array([-1,1])*tolerance/1440
    _, _, l, h = cos_limits(q,t)
    dmin, dmax = l[:,1::2]-h[:,0::2],h[:,1::2]-l[:,0::2]
    minimum = np.minimum(cmin*dmin,cmax*dmin)
    maximum = np.maximum(cmin*dmax,cmax*dmax)
    return [dict(month=month,minutes=tolerance,feasible=len(q),total=len(clock),
                 min_rise=minimum[:,j].min(),max_rise=maximum[:,j].max(),
                 min_C=cmin.min(),max_C=cmax.max())
            for j,month in enumerate(schedule.month)]


def run():
    # IERS predictions may be unavailable for planning dates. Accuracy to degrees
    # in elevation is sufficient. Times in the optimization are barycentric.
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=AstropyWarning)
        visits = schedule()
    records = []
    for name,times,low,high in datasets():
        for label,clock in zip(['joint','draws','ground','gaia'],clocks()):
            for margin in (15,30,60):
                rows = bound(clock,times,low,high,visits,margin)
                records.extend(dict(reduction=name,clock=label,**row) for row in rows)
    limits = pd.DataFrame(records)
    limits.to_csv(HERE/'bounds.csv',index=False,float_format='%.10g')
    selects = limits[(limits.clock=='draws') & (limits.minutes==15) & (limits.reduction=='QL')]
    visits = visits.merge(selects[['month','min_rise','max_rise']],on='month',how='left')
    visits.to_csv(HERE/'windows.csv',index=False,float_format='%.14g')
    print(visits.round(2).to_string(index=False))
    print(limits[limits.clock=='draws'].groupby(['reduction','minutes'])[
          ['min_rise','max_rise','min_C','max_C']].agg(
              dict(min_rise='min',max_rise='max',min_C='min',max_C='max')))


if __name__ == '__main__':
    run()
