"""Independent orbit draws and catalogue-level sensitivity experiments."""
import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri
from astropy.constants import GM_sun, M_earth, M_sun

from catalogue import ROOT
from ephemeris import ORBITS, time_grid, C, REFERENCE
from archive import Archive, GRID, CHANNEL, DT, mode, band
from search import ACTIVE, Templates

NINJ=4096


def random_orbits(t,rng):
    # Draw independently of the Sobol quadrature used in the search.
    r=ORBITS.iloc[t.target]
    def normal(name):
        a,b=r[name+'err1'],r[name+'err2']
        sd=max(abs(np.nan_to_num(a)),abs(np.nan_to_num(b)))
        if name=='pl_orbeccen' and sd>0:
            lo,hi=ndtr(-r[name]/sd),ndtr((.9-r[name])/sd)
            return r[name]+sd*ndtri(rng.uniform(lo,hi,NINJ))
        return rng.normal(r[name],sd,NINJ)
    period=normal('pl_orbper')
    t0=normal('pl_tranmid')
    if r.pl_tsystemref!='BJD-TDB':
        t0+=rng.uniform(-75/86400,75/86400,NINJ)
    m=normal('st_mass')
    e=normal('pl_orbeccen')
    i=np.radians(normal('pl_orbincl'))
    if r.pl_orbeccen>0 and not np.isfinite(r.pl_orblpererr1):
        w=rng.uniform(-np.pi,np.pi,NINJ)
    else:
        w=np.radians(np.nan_to_num(normal('pl_orblper')))
    mp=np.nan_to_num(r.pl_bmasse,nan=0.)*M_earth.value/M_sun.value
    K=(GM_sun.value*(m+mp)*2*np.pi/(period*86400))**(1/3)*m/(m+mp)*np.sin(i)/np.sqrt(1-e*e)
    # Independent solution for the transit angle using fixed-point iteration.
    f0=np.pi/2-w
    for _ in range(6):
        ang=f0+w
        f0=np.pi/2-w-np.arcsin(2*e*np.sin(f0)/(1+e*np.cos(f0))
                                *(1/np.sin(i)**2-np.sin(ang)**2))/2
    E0=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(f0/2))
    t,earth=time_grid(t.target,t.on)
    mean=(E0-e*np.sin(E0))[:,None,None]+2*np.pi*(t-t0[:,None,None])/period[:,None,None]
    E=(mean+np.pi)%(2*np.pi)-np.pi
    mean=E.copy()
    ec=e[:,None,None]
    for _ in range(10):
        E-=(E-ec*np.sin(E)-mean)/(1-ec*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+ec)*np.sin(E/2),np.sqrt(1-ec)*np.cos(E/2))
    v=K[:,None,None]*(np.cos(f+w[:,None,None])+(e*np.cos(w))[:,None,None])
    return np.exp(earth)[None,:,:]/(1-v/C)


def closest(grid,x):
    i=np.searchsorted(grid,x).clip(1,len(grid)-1)
    return np.where(abs(x-grid[i])<abs(x-grid[i-1]),grid[i],grid[i-1])


def inject(archive,index,row):
    rng=np.random.default_rng(55000+index)
    t=Templates(row)
    off=[archive.scan(i) for i in t.off]
    branches=np.unique(np.concatenate([mode(archive.scan(i).d) for i in t.on]))
    assert len(branches)==1
    instrument=branches[0]
    table=pd.read_csv(ROOT/'grid.csv')
    rates=np.sort(np.r_[table.slope[table['mode']==instrument].values,0.])
    ratio=random_orbits(t,rng)
    f0=(rng.choice(t.bins,NINJ)+rng.uniform(-5.,5.,NINJ))*1e6
    f=ratio/ratio[:,0,0,None,None]*f0[:,None,None]
    true=f[:,:,0]
    drift=(f[:,:,2]-f[:,:,0])/300.
    curv=f[:,:,1]-(f[:,:,0]+f[:,:,2])/2
    delta=drift-t.rest[None,:]*(f0/REFERENCE)[:,None]
    available=np.all((abs(drift)<=1.98)&(abs(drift)>=.04)&(abs(curv)<=3.)&
                     (delta*t.sense>=.12),axis=1)
    # In a rectangular frequency channel a steadily swept tone can contribute
    # at most this share of its power to a single bin in one integration.
    retention=np.minimum(1.,CHANNEL[instrument]/(DT[instrument]*abs(drift))).min(axis=1)
    common=dict(visit=index,planet=row.planet,run=row.run,bins=row.bins,mock_total=NINJ,
                true_in_support=int(available.sum()),instrument=instrument,
                median_abs_Hz_s=np.median(abs(drift[available,0])),
                median_best_bin=np.median(retention[available]))
    for sn in [25,50,100,200]:
        common['optimistic_above20_at_'+str(sn)]=int(np.sum(available&(sn*retention>=20)))
    rows=[]
    for label in ['quantized','jitter','missing']:
        jitter=label=='jitter'
        y=true+rng.normal(0.,CHANNEL[instrument] if jitter else 0.,true.shape)
        rate=drift+rng.normal(0.,GRID[instrument] if jitter else 0.,drift.shape)
        y=np.rint(np.rint(y/CHANNEL[instrument])*CHANNEL[instrument])
        rate=closest(rates,rate)
        valid=available & np.all(band(y)&(rate!=0),axis=1)
        if label=='missing':
            rate[np.arange(NINJ),rng.integers(0,3,size=NINJ)]=np.nan
            valid &= np.all(np.isfinite(rate),axis=1)
        stage=np.full(NINJ,-1)
        for j in np.flatnonzero(valid):
            stage[j]=t.match_known(y[j],rate[j],off)
        rows.append(dict(common,case=label,three_rows=int(valid.sum()),
               anchor_ok=int((stage>=2).sum()),trajectory_ok=int((stage>=3).sum()),
               fixed_ok=int((stage>=4).sum()),recovered=int((stage==5).sum()),
               fraction_all=(stage==5).mean(),fraction_supported=(stage==5).sum()/available.sum()))
    return rows


if __name__=='__main__':
    a=Archive()
    records=[]
    for i,r in ACTIVE.iterrows():
        outcome=inject(a,i,r)
        records.extend(outcome)
        print(i,[(d['case'],d['true_in_support'],d['trajectory_ok'],d['recovered']) for d in outcome],flush=True)
    table=pd.DataFrame(records)
    table.to_csv(ROOT/'injections.csv',index=False,float_format='%.10g')
    print(table.groupby('case')[['mock_total','true_in_support','trajectory_ok','fixed_ok','recovered']].sum())
