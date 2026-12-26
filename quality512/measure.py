"""Measure peaks in standard aperture flux with paired fast integrations."""
from argparse import ArgumentParser

import numpy as np
import pandas as pd
from astropy.io import fits

from fetch import targets, ROOT, local


class Series:
    def __init__(self, record):
        a = fits.getdata(local(record), 1)
        self.time = (a['TIME'].astype(float)-a['TIMECORR'])*86400
        self.days = a['TIME'].astype(float)
        self.cad = a['CADENCENO'].astype(int)
        self.q = a['QUALITY'].astype(int)
        self.flux = a['SAP_FLUX'].astype(float)
        self.background = a['SAP_BKG'].astype(float)
        self.x, self.y = (a['MOM_CENTR'+n].astype(float) for n in ('1','2'))
        self.pdc = a['PDCSAP_FLUX'].astype(float)
        self.ok = np.isfinite(self.time+self.flux) & np.isin(self.q,[0,512])
        quiet = self.ok & (self.q==0)
        pairs = quiet[:-1] & quiet[1:] & (np.diff(self.cad)==1)

        def sigma(x):
            d = np.diff(x)[pairs]
            return 1.4826*np.nanmedian(abs(d-np.nanmedian(d)))/np.sqrt(2.)

        self.s = max(sigma(self.flux),np.nanmedian(a['SAP_FLUX_ERR'][quiet]))
        self.sb = max(sigma(self.background),np.nanmedian(a['SAP_BKG_ERR'][quiet]))
        self.sx, self.sy = sigma(self.x), sigma(self.y)
        assert np.all(np.diff(self.cad)>0)

    def ix(self, c):
        j = np.searchsorted(self.cad,c).clip(max=len(self.cad)-1)
        return j, (self.cad[j]==c) & self.ok[j]


def baseline(s, i):
    c = s.cad[i]
    j, valid = s.ix(c+np.r_[-15:-2,3:16])
    if valid.sum()<16:
        return None
    return j[valid]


def slow_events(s, sign):
    # The windows are in actual cadence numbers even at telemetry gaps.
    c = s.cad[:,None]
    j, w = s.ix(c+np.r_[-2:3])
    peaks = np.flatnonzero(s.ok & (np.where(w,sign*s.flux[j],-np.inf).argmax(1)==2))
    events = []
    for i in peaks:
        ix = baseline(s,i)
        if ix is None:
            continue
        base = np.median(s.flux[ix])
        rise = sign*(s.flux[i]-base)
        if rise < max(8*s.s,.003*base):
            continue
        xy = [(x[i]-np.nanmedian(x[ix]))/sig for x,sig in ((s.x,s.sx),(s.y,s.sy))]
        pdc = s.pdc[ix]
        events.append(dict(cadence=s.cad[i],btjd=s.days[i],sign=sign,quality=s.q[i],
                           excess=rise/base,z=rise/s.s,
                           pdc=sign*(s.pdc[i]/np.nanmedian(pdc)-1) if np.isfinite(pdc).any() else np.nan,
                           zb=(s.background[i]-np.nanmedian(s.background[ix]))/s.sb,
                           centroid=np.hypot(*xy)))
    return events


def match(f,s,i):
    # Using nominal spacecraft midpoints avoids gaps and barycentric drifts.
    dt = np.arange(-50,51,20)
    j,w = f.ix(6*s.cad[i]+np.arange(6))
    if not w.all() or np.max(abs(f.time[j]-s.time[i]-dt))>2.:
        return None
    h, valid = f.ix(6*s.cad[i]+np.arange(-87,93))
    side = abs(f.time[h]-s.time[i])
    use = valid & (side>=240.) & (side<=1800.)
    if use.sum()<96:
        return None
    return j,h[use]


def support(sign, excess, zb, flux, base, sigma):
    z = sign*(flux-base)/sigma
    pair = np.minimum(z[:-1], z[1:]).max()
    frac = sign*(flux.mean()/base-1)
    return dict(pair=pair,fast_excess=frac,ratio=frac/excess,
                supported=int((pair>=4) and (.5<=frac/excess<=2) and (zb<5)))


def measure(f,s,e,hour):
    i,v = s.ix(e['cadence']+30*hour)
    # A shift changes the fast product only. The slow peak and its background
    # are kept fixed. A missing slow clock at the destination is untested.
    if s.cad[i]!=e['cadence']+30*hour or not np.isfinite(s.time[i]):
        return None
    matched = match(f,s,i)
    if matched is None:
        return None
    j,side = matched
    r = support(e['sign'],e['excess'],e['zb'],f.flux[j],np.median(f.flux[side]),f.s)
    r.update(fast_flagged=int(np.sum(f.q[j]!=0)))
    if not hour:
        r.update({f'z{k}':v for k,v in enumerate(e['sign']*(f.flux[j]-np.median(f.flux[side]))/f.s)})
    return r


def pulse(t, onset, tau, width):
    a = np.maximum(0,(t-onset-width*.5)/tau)
    b = np.maximum(0,(t-onset+width*.5)/tau)
    return tau*(np.exp(-a)-np.exp(-b))/width


def recover(f,s,rng,amplitude,tau):
    n = 128
    covered = triggered = recovered = 0
    for i in rng.integers(0,len(s.time),size=n):
        start = rng.uniform(-60.,60.)
        shift = int(np.argmax(pulse(np.array([0.,120.]),start,tau,120)))
        target = s.cad[i]+shift
        k,w = s.ix(target)
        if not w:
            continue
        ix = baseline(s,k)
        matched = match(f,s,k)
        if ix is None or matched is None:
            continue
        j,side = matched
        covered += 1
        onset = s.time[k]+start-120*shift
        levels = np.median(s.flux[ix]), np.median(f.flux[side])

        def add(series,index,width,level):
            return series.flux[index]+level*amplitude*pulse(series.time[index],onset,tau,width)

        win, good = s.ix(target+np.arange(-2,3))
        peak = add(s,win,120,levels[0])
        base = np.median(add(s,ix,120,levels[0]))
        rise = peak[2]-base
        if rise<max(8*s.s,.003*base) or np.where(good,peak,-np.inf).argmax()!=2:
            continue
        triggered += 1
        zb = (s.background[k]-np.nanmedian(s.background[ix]))/s.sb
        check = support(1,rise/base,zb,add(f,j,20,levels[1]),
                        np.median(add(f,side,20,levels[1])),f.s)
        recovered += check['supported']
    return dict(amplitude=amplitude,tau=tau,trials=n,covered=covered,triggered=triggered,recovered=recovered)


def store(rows,part,kind):
    data = pd.DataFrame(rows)
    data.to_csv(ROOT/f'{part}_{kind}.csv', index=False, float_format='%.11g')
    return data


def run(part):
    records, cover, offsets, trials = [], [], [], []
    for group, a, b in targets():
        if group!=part:
            continue
        f,s = Series(a), Series(b)
        meta = dict(tic=a.archive_tic,sector=a.sector)
        use = s.ok
        cover.append(dict(**meta,usable=int(use.sum()),flagged=int((use&(s.q==512)).sum()),
                          slow_noise=s.s/np.median(s.flux[use]),fast_noise=f.s/np.median(f.flux[f.ok])))
        for sign in [1,-1]:
            events = slow_events(s,sign)
            for e in events:
                for hour in range(-3,4):
                    m = measure(f,s,e,hour)
                    if hour==0:
                        records.append({**meta,**e,**(m or {})})
                    offsets.append(dict(**meta,cadence=e['cadence'],quality=e['quality'],
                                        sign=sign,hour=hour,covered=int(bool(m)),
                                        supported=m['supported'] if m else 0))
        rng = np.random.default_rng([931,a.archive_tic,a.sector])
        for a0 in [.01,.05]:
            for tau in [30.,120.]:
                trials.append({**meta,**recover(f,s,rng,a0,tau)})
        print(meta, len(records),flush=True)
    store(cover,part,'coverage')
    data = store(records,part,'peaks')
    store(offsets,part,'shifts')
    store(trials,part,'recovery')
    print(data.groupby(['quality','sign']).supported.agg(['size','count','sum']))


if __name__=='__main__':
    p = ArgumentParser()
    p.add_argument('part',choices=['first','later'])
    run(p.parse_args().part)
