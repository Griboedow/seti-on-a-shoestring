"""Dose and blend sensitivity, plus a diagnostic of frequency partition dependence."""
import sys
import numpy as np
import pandas as pd
from intensity import HERE, pin, windows, bands, compare
from reduction import locked, combine
from forecast import mass, perturb, assess, summary

FILES = ["phase_lock.json","dilution.md","dilution.py","sums.npz","sky.csv","summary.csv"]
FRACTIONS = {"full":1.,"half":.5,"quarter":.25,"tenth":.1}


def fractions(name,v):
    y = v[2]
    for row,s,r in windows(name,v):
        if not row["keep"]:
            continue
        k = row["bin"]
        a,b = r[r<k][-3:],r[r>k][:3]
        if len(a)==len(b)==3:
            level = np.interp(k,[a.mean(),b.mean()],[y[a].mean(),y[b].mean()])
            mode = "linear"
        else:
            level = np.median(y[r])
            mode = "median"
        total = y[s].sum()
        assert total>0
        yield dict(burst=name,bin=k,mode=mode,total=total,base=3*level,
                   f=float(np.clip(1.-3*level/total,0.,1.)))


def split(name,data):
    ch = np.hstack(bands(name))
    x = (data[:,0,0]*data[:,0,1].conj()).imag
    k = (len(ch)+1)//2
    masks = [np.arange(len(ch))<k,ch%2==0,ch<=np.sort(ch)[k-1]]
    rng = np.random.default_rng(59120+int(name[-1]))
    masks.extend(rng.permutation(masks[0]) for _ in range(999))
    a = np.stack(masks)
    signs = np.stack((a@x.T>0,(~a)@x.T>0),axis=-1)
    counts = (signs[:,:,0]==signs[:,:,1]).sum(axis=1)
    null = np.ones(1)
    for i in range(0,len(x),16):
        block = signs[0,i:i+16]
        null = np.convolve(null,mass(len(block),*map(int,block.sum(axis=0))))
    n = counts[0]
    lo,md,hi = np.quantile(counts[3:],[.025,.5,.975])
    return dict(burst=name,n=len(x),original=n,lower=null[:n+1].sum(),upper=null[n:].sum(),
                parity=counts[1],halves=counts[2],low=lo,median=md,high=hi,
                leq=int((counts[3:]<=n).sum()))


def simulate(name,data,f):
    stage = 91200+int(name[-1])
    z = combine(name,data)
    x,y = z[:,0],z[:,1]
    g,idx = np.divmod(np.arange(len(z)),16)
    levels = {label:np.full((len(z),1),v) for label,v in FRACTIONS.items()}
    levels["local"] = f[:,None]
    for seed in range(64):
        for gen,u in perturb(stage,seed,g,idx):
            delta = np.exp(2j*np.deg2rad(12.*u))
            for label,w in levels.items():
                a = x*((1.-w)+w*delta)
                hits = int(((a.sum(axis=1).imag>0)==(u[:,0]>0)).sum()) if u.shape[1]==1 else -1
                for informed in (False,True):
                    scale = 12.*np.maximum(.1,w) if informed else 12.
                    result,_ = assess(a,y,g,scale)
                    yield dict(burst=name,scale=12,model=label,informed=informed,
                               generator=gen,seed=seed,correct=hits,**result)


def run():
    locked()
    pin("blend_lock.json",FILES)
    details,cases,parts = [],[],[]
    with np.load(HERE/"profiles.npz") as profiles,np.load(HERE/"sums.npz") as data:
        for name in ("B1","B2","B3"):
            parts.append(split(name,data[name]))
            if name=="B3":
                continue
            rows = list(fractions(name,profiles[name]))
            details.extend(rows)
            q = np.array([v["f"] for v in rows])
            cases.extend(simulate(name,data[name],q))
    all_trials = pd.DataFrame(cases)
    out = []
    for (model,informed),v in all_trials.groupby(["model","informed"]):
        s = summary(v)
        other = s[s.generator!="map"]
        ok = (other[other.generator=="timer"].joint.max()==0 and other.joint.max()<=3)
        s["usable"] = (s.generator=="map") & (s.joint>=48) & ok
        out.append(s.assign(model=model,informed=informed))
    return pd.DataFrame(details),pd.DataFrame(parts),pd.concat(out,ignore_index=True)


if __name__=="__main__":
    if "--lock" in sys.argv:
        locked()
        pin("blend_lock.json",FILES,True)
        raise SystemExit
    t,p,s = run()
    for name,q in (("fractions",t),("partitions",p),("dilution",s)):
        compare(name,q,True)
    print(t.groupby("burst").f.describe().round(4).to_string())
    print(p.round(5).to_string(index=False))
    print(s[s.generator=="map"].round(4).to_string(index=False))
