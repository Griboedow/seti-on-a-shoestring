"""One prespecified scale for a quadratic angle forecast and its frequency controls."""
from pathlib import Path
from math import comb
from functools import lru_cache
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"phase_magnitude"))
from experiment import evaluate
from dynamics import signals, HALF


@lru_cache(maxsize=None)
def counts(n,a,b):
    v = np.zeros(n+1)
    for k in range(max(a+b-n,0),min(a,b)+1):
        v[n-a-b+2*k] = comb(a,k)*comb(n-a,b-k)/comb(n,b)
    return v


def pa(x):
    return np.rad2deg(np.angle(x))*.5


def read(x,scale):
    return np.exp(1j*HALF*np.clip(pa(x)/scale,-1.,1.))


def assess(x,y,g,scale):
    a,b = x.imag.T>0
    agree = int((a==b).sum())
    p = np.ones(1)
    for j in np.unique(g):
        m = g==j
        p = np.convolve(p,counts(int(m.sum()),int(a[m].sum()),int(b[m].sum())))
    upper = float(p[agree:].sum())
    shared = bool(min(a.mean(),b.mean(),1-a.mean(),1-b.mean())>=.20
                  and agree>=.70*len(a) and upper<=.01)
    d = evaluate(read(x,scale),read(y,scale),g)
    one = d[0]["passed"] and d[1]["passed"]
    two = d[2]["passed"] and d[3]["passed"]
    return dict(n=len(a),a=int(a.sum()),b=int(b.sum()),agree=agree,upper=upper,
                expected=np.arange(len(p))@p,shared=shared,one=one,two=two,
                passed=bool(shared and one and two and d[2]["n"]>=24)),d


def controls(stage,seed,g,idx):
    n = int(g.max())+1
    seq = signals(stage,seed,n)
    for name,q in seq.items():
        if name=="timer" and seed:
            continue
        yield name,q[g,idx,None]/HALF
    y = signals(stage+2100,seed,n)["map"]
    yield "separate",np.column_stack((seq["map"][g,idx],y[g,idx]))/HALF


def run(tab,z,clipped):
    allsky,dirs,angles,trials = [],[],[],[]
    for j,key in enumerate(("A","B")):
        m = tab.group==key
        t = tab[m]
        x,y = z[m.to_numpy(),0],z[m.to_numpy(),1]
        g,idx = np.divmod(np.arange(len(x)),16)
        f = t.f.to_numpy()[:,None]
        r,rows = assess(x,y,g,12.)
        q = clipped[m.to_numpy()]
        clean = (t.clip_peak.to_numpy()==0)&(t.clip_ref.to_numpy()==0)&(q==0)
        matches = (x[:,0].imag>0)==(x[:,1].imag>0)
        allsky.append(dict(group=key,**r,off_agree=int(((y[:,0].imag>0)==(y[:,1].imag>0)).sum()),
                           median_a=np.median(abs(pa(x[:,0]))),median_b=np.median(abs(pa(x[:,1]))),
                           median_gap=np.median(abs(pa(x[:,0]*x[:,1].conj()))),
                           clean=int(clean.sum()),clean_agree=int(matches[clean].sum()),
                           with_endpoint=int((q>0).sum())))
        dirs.extend(dict(group=key,**u) for u in rows)
        angles.extend(dict(group=key,spin=s,offset=k,a=pa(v[0]),b=pa(v[1]),
                           cross_clip=rate,clean=ok) for (s,k),v,rate,ok in
                      zip(t[["spin","offset"]].values,x,q,clean))
        for seed in range(64):
            for gen,u in controls(584380+j,seed,g,idx):
                full = np.exp(2j*np.deg2rad(12.*u))
                for model,h in (("full",np.ones_like(f)),("local",f)):
                    replay = x*(1.-h+h*full)
                    sign = (replay.sum(axis=1).imag>0)
                    hits = int((sign==(u[:,0]>0)).sum()) if u.shape[1]==1 else -1
                    stats,_ = assess(replay,y,g,12.*np.maximum(h,.1))
                    trials.append(dict(group=key,model=model,seed=seed,generator=gen,hits=hits,**stats))
    t = pd.DataFrame(trials)
    a = t.groupby(["model","generator","seed"],as_index=False).agg(
        n=("n","sum"),hits=("hits","sum"),shared=("shared","all"),one=("one","all"),
        two=("two","all"),joint=("passed","all"))
    s = a.groupby(["model","generator"],as_index=False).agg(
        trials=("seed","size"),n=("n","sum"),hits=("hits","sum"),shared=("shared","sum"),
        one=("one","sum"),two=("two","sum"),joint=("joint","sum"))
    s.loc[s.hits<0,"hits"] = -1
    return pd.DataFrame(allsky),pd.DataFrame(dirs),pd.DataFrame(angles),t,s
