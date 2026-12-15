"""Quantization, exact sign bounds and a separate test for opposite phase rotations."""
from functools import lru_cache
from math import comb
import sys

import numpy as np
import pandas as pd

from responses import SECTIONS, FITS, HERE, plan, pack, save, pin


def sectors(z,n):
    return np.rint(np.angle(z)*(n/(2*np.pi))).astype(int)%n


def cosine(p,t,n):
    # All n divisible by four. Preserve zeros at the quadrature angles.
    d = (sectors(p,n)-sectors(t,n))%n
    k = np.minimum(d,n-d)
    m = np.minimum(k,n//2-k)
    return np.sign(n//4-k)*np.cos(2*np.pi*m/n)


def contributions(p,t):
    assert np.all(p.real!=0) and np.all(p.imag!=0)
    assert np.all(t.real!=0) and np.all(t.imag!=0)
    w = abs(p)*abs(t)
    h = np.sign(p.real)*np.sign(t.real)
    v = np.sign(p.imag)*np.sign(t.imag)
    exact = (p.conj()*t).real
    yield "horizontal",h,False
    yield "quadrant",(h+v)/2,False
    for levels in (8,16):
        c = cosine(p,t,levels)
        yield "phase"+str(levels),c,False
        yield "weighted"+str(levels),w*c,True
    yield "phase",exact/w,False
    yield "full",exact,True


def credit(v,scale):
    return .5+.5*np.sign(np.where(abs(v)<=1.e-12*scale,0.,v))


def totals(p,t):
    weights = (abs(p)*abs(t)).sum(axis=(1,2))
    ans = {}
    for method,terms,weighted in contributions(p,t):
        ans[method] = credit(terms.sum(axis=(1,2)),weights if weighted else 1.)
    return ans


def local_bound(p,t):
    x,y = p.real>0,t.real>0
    z = 2*x+y
    a = np.bincount(z.ravel(),minlength=4)
    b = np.bincount((2*x+(~y)).ravel(),minlength=4)
    n = 2*x.size
    mistakes = int(np.minimum(a,b).sum())
    direct = credit((p.conj()*t).real,abs(p)*abs(t))
    return dict(pairs=n,min_errors=mistakes,bound=1-mistakes/n,
                complex_accuracy=direct.mean(),**{f"pos{i}":k for i,k in enumerate(a)},
                **{f"neg{i}":k for i,k in enumerate(b)})


def interval(delta,frame,key):
    _,ix = np.unique(frame,return_inverse=True)
    total = np.bincount(ix,weights=delta)
    n = np.bincount(ix)
    rng = np.random.default_rng([30187,*key])
    draw = rng.integers(len(n),size=(1999,len(n)))
    z = total[draw].sum(axis=1)/n[draw].sum(axis=1)
    return np.quantile(z,[.025,.975])


@lru_cache(maxsize=None)
def exact(n,m,k):
    pmf = np.zeros(n+1)
    for j in range(max(0,m+k-n),min(m,k)+1):
        pmf[n-m-k+2*j] += comb(m,j)*comb(n-m,k-j)/comb(n,k)
    return pmf


def agreement(signs,groups):
    a,b = signs.T
    correct = int(np.sum(a==b))
    pmf = np.ones(1)
    for ix in groups:
        pmf = np.convolve(pmf,exact(len(ix),int(a[ix].sum()),int(b[ix].sum())))
    assert abs(pmf.sum()-1)<1.e-11
    return dict(first=int(a.sum()),second=int(b.sum()),agree=correct,
                expected=np.arange(len(pmf))@pmf,upper=pmf[correct:].sum())


def hand(z):
    h = z.sum(axis=1)
    return h[:,0]*h[:,1].conj()


def split(z):
    return np.column_stack([hand(z[:,j::2]) for j in [0,1]])


def decisions(near,blank,frame,key):
    a,b = hand(near),hand(blank)
    rng = np.random.default_rng([60791,*key])
    theta = rng.uniform(-np.pi,np.pi,len(a))
    change = np.exp(1j*theta[:,None,None])
    np.testing.assert_allclose(hand(near*change),a,rtol=1.e-10,atol=1.e-9)
    correct = credit(a.real,abs(a))
    background = credit(b.real,abs(b))
    ha,hb = split(near),split(blank)
    groups = [np.flatnonzero(frame==x) for x in np.unique(frame)]
    n = len(a)
    out = []
    def test(shifts,kind,trial):
        obs = agreement((ha*shifts).imag>0,groups)
        ref = agreement((hb*shifts).imag>0,groups)
        ok = (min(obs["first"],obs["second"])>=.2*n and
              max(obs["first"],obs["second"])<=.8*n and obs["agree"]>=.60*n and
              obs["agree"]-ref["agree"]>=.1*n and obs["upper"]<=.01)
        out.append(dict(kind=kind,trial=trial,n=n,**obs,blank=ref["agree"],passed=bool(ok)))
    test(1,"sky",0)
    for i in range(24):
        test(1j*rng.choice([-1,1],(n,1)),"common",i)
        test(1j*rng.choice([-1,1],(n,2)),"independent",i)
    nc,ni = [sum(r["passed"] for r in out if r["kind"]==v) for v in ("common","independent")]
    return dict(opposite=correct.mean(),comparison=background.mean(),
                useful=correct.mean()>=.65 and (correct-background).mean()>=.10,
                common=nc,independent=ni,sensitive=nc>=20 and ni<=1,observed=out[0]["passed"]),out


def analyze(info,values,section):
    stats,singles,decisions_table,trials = [],[],[],[]
    for day,df in info.groupby("mjd",sort=False):
        frame = df.frame.to_numpy()
        key = [int(day),SECTIONS[section][0]]
        for j,method in enumerate(FITS):
            label = dict(mjd=day,fit=method)
            x = values[df.index,j]
            p,t,b = x[:,0],x[:,1],x[:,2]
            results = {}
            for name,v in [("near",t),("blank",b)]:
                results[name] = totals(p,v)
                for k,scores in results[name].items():
                    stats.append(dict(**label,window=name,method=k,n=len(df),
                                      correct=int((scores==1).sum()),ties=int((scores==.5).sum()),
                                      accuracy=scores.mean()))
                singles.append(dict(**label,window=name,**local_bound(p,v)))
            real,control = results["near"],results["blank"]
            delta = real["full"]-real["horizontal"]
            lo,hi = interval(delta,frame,key)
            pol,draws = decisions(p.conj()*t,p.conj()*b,frame,key)
            trials.extend(dict(**label,**row) for row in draws)
            acc = real["full"].mean()
            ref = control["full"].mean()
            diff = (real["weighted8"]-real["full"]).mean()
            decisions_table.append(dict(**label,n=len(df),frames=len(np.unique(frame)),full=acc,
                                        earlier=ref,gain=delta.mean(),low=lo,high=hi,delta8=diff,
                                        useful_sign=acc>=.70 and acc-ref>=.10 and delta.mean()>=.05,
                                        within3=abs(diff)<=.03,**pol))
    return {k:pd.DataFrame(v) for k,v in [("accuracy",stats),("bound",singles),
                                           ("outcomes",decisions_table),("trials",trials)]}


def benchmark(section,create=False,raw=False):
    data = pack(section,create,raw)
    return {name:save(section+"_"+name,df,create) for name,df in analyze(*data,section).items()}


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    for section in SECTIONS:
        if "--"+section in sys.argv:
            tables = benchmark(section,"--create" in sys.argv,"--raw" in sys.argv)
            print(tables["outcomes"].round(5).to_string(index=False))
            print(tables["trials"].query('kind=="sky"').round(5).to_string(index=False))
