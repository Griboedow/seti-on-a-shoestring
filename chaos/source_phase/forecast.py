"""Cross-frequency tests of a prescribed sequence of linear position-angle offsets."""
from functools import lru_cache
from math import comb
import sys
import numpy as np
import pandas as pd
from intensity import HERE, BAD, selections, compare
from reduction import locked, products, combine

sys.path.insert(0,str(HERE.parent/"phase_magnitude"))
from experiment import evaluate
from dynamics import signals, HALF

SCALES = (3,6,12,24)


@lru_cache(maxsize=None)
def mass(n,a,b):
    v = np.zeros(n+1)
    for i in range(max(0,a+b-n),min(a,b)+1):
        v[n-a-b+2*i] += comb(a,i)*comb(n-a,b-i)/comb(n,b)
    return v


def signs(x,frame):
    a,b = x.imag.T>0
    agree = int((a==b).sum())
    p = np.ones(1)
    for j in np.unique(frame):
        keep = frame==j
        p = np.convolve(p,mass(int(keep.sum()),int(a[keep].sum()),int(b[keep].sum())))
    upper = float(p[agree:].sum())
    return dict(pos_a=int(a.sum()),pos_b=int(b.sum()),agree=agree,upper=upper,
                expected=float(np.arange(len(p))@p),
                shared=bool(min(a.mean(),b.mean(),1-a.mean(),1-b.mean())>=.20
                            and agree>=.70*len(a) and upper<=.01))


def shuffled(x,g,stage):
    a,b = x.imag.T>0
    rng = np.random.default_rng(stage)
    total = np.zeros(999,int)
    for j in np.unique(g):
        q = g==j
        order = np.argsort(rng.random((len(total),q.sum())),axis=1)
        total += (a[q]==b[q][order]).sum(axis=1)
    return ((total>=(a==b).sum()).sum()+1)/1000.


def angle(x):
    return .5*np.rad2deg(np.angle(x))


def view(v,scale):
    # The source angle is modulo 180 degrees. Clip before converting the phase
    # to the earlier reader's units so angles outside the scale never wrap.
    return np.exp(1j*HALF*np.clip(angle(v)/scale,-1.,1.))


def assess(x,y,g,scale):
    sign = signs(x,g)
    d = evaluate(view(x,scale),view(y,scale),g)
    a,b,c,e = d
    r = dict(n=len(x),pairs=c["n"],**sign,acc1=(a["acc"]+b["acc"])/2,
             acc2=(c["acc"]+e["acc"])/2,one=a["passed"] and b["passed"],
             two=c["passed"] and e["passed"])
    r["passed"] = bool(r["one"] and r["two"] and sign["shared"] and c["n"]>=24)
    return r,d


def perturb(stage,seed,g,idx):
    n = int(g.max())+1
    allq = signals(stage,seed,n)
    for name,q in allq.items():
        if name=="timer" and seed:
            continue
        x = q[g,idx]/HALF
        yield name,x[:,None]
    other = signals(stage+2100,seed,n)["map"]
    yield "separate",np.column_stack((allq["map"][g,idx],other[g,idx]))/HALF


def run(data):
    locked()
    sky,dirs,angles,trials = [],[],[],[]
    with np.load(HERE/"profiles.npz") as profiles:
        peaks = selections(profiles)
    for name in BAD:
        z = combine(name,data[name])
        a,b = z[:,0],z[:,1]
        stage = 91200+int(name[-1])
        q = peaks[(peaks.burst==name)&peaks.keep]
        assert len(a)==len(q)
        g,idx = np.divmod(np.arange(len(a)),16)
        obs,allrows = assess(a,b,g,12)
        ang,off = angle(a),angle(b)
        gap = angle(a[:,0]*a[:,1].conj())
        sky.append(dict(burst=name,**obs,permutation=shuffled(a,g,stage),
                        median_a=np.median(abs(ang[:,0])),median_b=np.median(abs(ang[:,1])),
                        difference=np.median(abs(gap)),off_agree=signs(b,g)["agree"]))
        dirs.extend(dict(burst=name,**row) for row in allrows)
        for k,t in enumerate(q.bin):
            angles.append(dict(burst=name,bin=t,a=ang[k,0],b=ang[k,1],diff=gap[k],
                               off_a=off[k,0],off_b=off[k,1]))
        if name=="B3":
            continue
        for seed in range(64):
            for gen,u in perturb(stage,seed,g,idx):
                for scale in SCALES:
                    x = a*np.exp(2j*np.deg2rad(scale*u))
                    metrics,_ = assess(x,b,g,scale)
                    hits = int(((x.sum(axis=1).imag>0)==(u[:,0]>0)).sum()) if u.shape[1]==1 else -1
                    trials.append(dict(burst=name,scale=scale,generator=gen,seed=seed,
                                       correct=hits,**metrics))
    return tuple(pd.DataFrame(v) for v in (sky,dirs,angles,trials))


def summary(t):
    m = t.groupby(["scale","generator","seed"],as_index=False).agg(
        n=("n","sum"),hits=("correct","sum"),one=("one","all"),two=("two","all"),
        shared=("shared","all"),joint=("passed","all"),acc1=("acc1","mean"),acc2=("acc2","mean"))
    assert set(m.n)=={139}
    q = m.groupby(["scale","generator"],as_index=False).agg(
        trials=("seed","size"),n=("n","sum"),hits=("hits","sum"),
        shared=("shared","sum"),one=("one","sum"),two=("two","sum"),joint=("joint","sum"),
        acc1=("acc1","mean"),acc2=("acc2","mean"))
    q.loc[q.hits<0,"hits"] = -1
    return q


if __name__=="__main__":
    if "--lock" in sys.argv:
        locked(True)
        raise SystemExit
    a,b,c,d = run(products(True))
    e = summary(d)
    for key,v in zip(("sky","directions","angles","trials","summary"),(a,b,c,d,e)):
        compare(key,v,True)
    for v in (a,b,e):
        print(v.round(5).to_string(index=False),flush=True)
