"""Generate all one-way Hohmann clocks from the two observed transit ephemerides."""
from pathlib import Path
from itertools import permutations
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
CAT=ROOT.parent/'relay'/'planets.csv'
START,END=120.,1610.
N=4096

def clock(p,q,t0,t1):
    flight=.5*((p**(2./3)+q**(2./3))/2.)**1.5
    syn=1./abs(1./p-1./q)
    base=(.5+t1/q-t0/p-flight/q)/(1./q-1./p)
    start=START+np.remainder(base-START,syn)
    return flight,syn,start

def schedules():
    planets=pd.read_csv(CAT)
    rows=[]
    for kic,g in planets.groupby('kepid'):
        for a,b in permutations(g.itertuples(),2):
            t,s,u=clock(a.koi_period,b.koi_period,a.koi_time0bk,b.koi_time0bk)
            rows.append(dict(kic=kic,src=a.kepoi_name,dst=b.kepoi_name,origin=a.kepler_name,
                destination=b.kepler_name,p=a.koi_period,q=b.koi_period,t0=a.koi_time0bk,t1=b.koi_time0bk,
                travel=t,synodic=s,launch=u))
    d=pd.DataFrame(rows)
    assert len(d)==1578 and d.kic.nunique()==357 and not d.duplicated(['kic','src','dst']).any()
    return d

def dates(r,lo=START,hi=END):
    t=r.launch+np.arange(np.ceil((lo-r.launch)/r.synodic),
                         1+np.floor((hi-r.travel-r.launch)/r.synodic))*r.synodic
    return t,t+r.travel

def verify(q):
    for r in q.itertuples():
        a,b=dates(r)
        z=(b-r.t1)/r.q-(a-r.t0)/r.p-.5
        assert np.all(abs(z-np.rint(z))<1.e-8)
        assert np.all(a>=START-1.e-8) and np.all(b<=END+1.e-8)
        assert min(r.p,r.q)/2<r.travel<max(r.p,r.q)/2
        if len(a)>1:assert np.allclose(np.diff(a),r.synodic)
        rr=clock(r.q,r.p,r.t1,r.t0)
        assert abs(rr[0]-r.travel)<1.e-10 and abs(rr[1]-r.synodic)<1.e-9

if __name__=='__main__':
    d=schedules()
    verify(d)
    d.to_csv(ROOT/'schedules.csv',index=False,lineterminator='\n')
    print(d[['travel','synodic']].describe().round(4).to_string())
