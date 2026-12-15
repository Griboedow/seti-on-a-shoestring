"""Paired frequency budgets, interleaved sign estimates and fully conditional controls."""
import numpy as np
import pandas as pd
from ranges import BANDS, KNOWN
from agreement import distribution

OLD = [BANDS.index(f) for f in KNOWN]


def masks(layout,k):
    idx = np.arange(len(layout))
    ok = ~layout.excluded.to_numpy()
    a = idx[ok]
    blocks = [a[a//32==j] for j in range(len(idx)//32)]
    for j in range(1,len(blocks)):
        prev,now = blocks[j-1],blocks[j]
        if min(len(prev),len(now))<24:
            continue
        def choose(x,n):
            return x[np.floor((np.arange(n)+.5)*len(x)/n).astype(int)]
        train = choose(prev,k)
        test = np.setdiff1d(now,choose(now,k))
        both = np.setdiff1d(test,choose(now,16-k))
        yield j,train,test,both


def agreestat(x,frame):
    a,b = x[:,::2].sum(axis=1)>0,x[:,1::2].sum(axis=1)>0
    pmf = np.ones(1)
    for k in np.unique(frame):
        ii = frame==k
        pmf = np.convolve(pmf,distribution(int(ii.sum()),int(a[ii].sum()),int(b[ii].sum())))
    n = int(np.sum(a==b))
    return dict(agree=n,negative1=int(np.sum(~a)),negative2=int(np.sum(~b)),
                expected=float(np.arange(len(pmf))@pmf),upper=float(pmf[n:].sum()))


def control(day,q,z):
    x,y = z[:,0],z[:,1]
    n = len(q)
    frame = q.frame.to_numpy()
    blank = agreestat(y,frame)
    rng = np.random.default_rng([32801,int(day)])
    signs = rng.choice([-1,1],size=n)
    state = np.cos(rng.uniform(0,np.pi))
    a = []
    for _ in range(n):
        state = 1.-2.*state*state
        a.append(1 if state>=0 else -1)
    independent = np.repeat(rng.choice([-1,1],size=(n,2))[:,None,:],4,axis=1).reshape(n,8)
    rows = []
    for kind,u in (("sky",np.ones(n,int)),("random",signs),("map",np.array(a)),
                   ("timer",2*(np.arange(n)%2)-1),("separate",independent)):
        m = u[:,None] if u.ndim==1 else u
        obs = x*m
        r = agreestat(obs,frame)
        passed = (min(r["negative1"],r["negative2"])>=.20*n
                  and max(r["negative1"],r["negative2"])<=.80*n
                  and r["agree"]>=.65*n and r["agree"]-blank["agree"]>=.10*n
                  and r["upper"]<=.01)
        hits = int(np.sum((obs.sum(axis=1)>0)==(u>0))) if u.ndim==1 and kind!="sky" else -1
        rows.append(dict(mjd=day,case=kind,n=n,**r,blank=blank["agree"],hits=hits,passed=bool(passed)))
    return rows


def compare(q,z):
    rows,tests,decisions,correlations = [],[],[],[]
    for day,a in q.groupby("mjd"):
        vals = {}
        for k,r in a.groupby("k"):
            d = z[r.index]
            use = r.common.to_numpy()
            for subset,mask in (("all",np.ones(len(r),bool)),("common",use)):
                for name,jj in (("two",OLD),("eight",np.arange(8))):
                    v = d[mask][:,:,jj].sum(axis=2)
                    signs = v>0
                    rows.append(dict(mjd=day,k=k,subset=subset,bands=name,n=len(v),
                                     positive=int(signs[:,0].sum()),blank=int(signs[:,1].sum()),
                                     acc=signs[:,0].mean(),gain=signs[:,0].mean()-signs[:,1].mean()))
                    if subset=="common":
                        vals[k,name] = r[mask]["index"].to_numpy(),r[mask].frame.to_numpy(),signs
            if k==12:
                tests.extend(control(day,r,d))
            c = np.corrcoef((d[:,0]>0).astype(float),rowvar=False)
            for i,j in zip(*np.triu_indices(8,1)):
                correlations.append(dict(mjd=day,k=k,first=BANDS[i],second=BANDS[j],r=c[i,j]))
        idx,frames,base = vals[12,"two"]
        rng = np.random.default_rng([98288,int(day)])
        groups = np.unique(frames)
        draw = rng.integers(len(groups),size=(1999,len(groups)))
        denom = np.array([np.sum(frames==g) for g in groups])[draw].sum(axis=1)
        for k in (4,12):
            i,group,v = vals[k,"eight"]
            assert np.array_equal(idx,i) and np.array_equal(frames,group)
            diff = v[:,0].astype(int)-base[:,0]
            advantage = v[:,0].mean()-v[:,1].mean()
            gains = np.array([diff[frames==g].sum() for g in groups])
            lo,hi = np.quantile(gains[draw].sum(axis=1)/denom,[.025,.975])
            ok = diff.sum()>=0 and advantage>=.10 if k==4 else diff.mean()>=.05
            decisions.append(dict(mjd=day,k=k,n=len(v),eight=int(v[:,0].sum()),
                                  two12=int(base[:,0].sum()),blank8=int(v[:,1].sum()),
                                  delta=diff.mean(),low=lo,high=hi,passed=bool(ok)))
    return tuple(pd.DataFrame(v) for v in (rows,decisions,tests,correlations))
