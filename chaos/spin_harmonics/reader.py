"""One-to-two spin harmonic phase transfer on disjoint detector groups."""
import sys
import numpy as np
import pandas as pd
from moments import HERE, pin, save
sys.path.insert(0,str(HERE.parent/"phase_magnitude"))
from dynamics import signals, HALF

SCALES = (11.25,22.5,45.)


def visits():
    with np.load(HERE/"moments.npz") as data:
        for row in pd.read_csv(HERE/"visits.csv").itertuples():
            key = str(row.obsid)
            z,n,b = (data[k+key] for k in ("z","n","b"))
            valid = np.flatnonzero(n.min(axis=1)>0)
            labels = b[valid]
            first = np.r_[True,(np.diff(valid)>1)|(np.diff(labels)!=0)]
            blocks = np.cumsum(first)-1
            rank = np.arange(len(valid))-np.maximum.accumulate(np.flatnonzero(np.ones(len(valid)))*first)
            new = (rank%16)==0
            frame = np.cumsum(new)-1
            starts = np.flatnonzero(first)
            sizes = np.diff(np.r_[starts,len(valid)])
            displaced = starts[blocks]+(rank+7)%sizes[blocks]
            yield row,z[valid],frame,rank%16,blocks,starts,displaced


def relative(z,blocks,starts):
    # z is a sum of unit photon phasors. The sum over all spins is photon weighted.
    origin = np.add.reduceat(z,starts,axis=0)[blocks]
    return np.angle(z*origin.conj())


def metrics(z,frame,blocks,starts,displaced,scale):
    a = relative(z,blocks,starts)
    rows = []
    for j in (0,1):
        x,y = a[:,j,0],a[:,1-j,1]
        control = y[displaced]
        agree = np.mean((x>0)==(y>0))
        balance = min(np.mean(x>0),np.mean(x<=0),np.mean(y>0),np.mean(y<=0))
        def cos_gap(u):
            return float(np.mean(np.cos(u-2*x)))
        shape,baseline = cos_gap(y),cos_gap(control)
        diff = np.rad2deg(abs(np.angle(np.exp(1j*(y-2*x)))))/2
        w = np.clip(np.rad2deg(x)/scale,-1.,1.)
        for h in (1,2):
            w = 1.-2*w*w
            use = frame[h:]==frame[:-h]
            p = w[:-h][use]>0
            t = y[h:][use]>0
            off = control[h:][use]>0
            score = np.mean(t==p)
            blank = np.mean(off==p)
            px,py = p.mean(),t.mean()
            chance = px*py+(1.-px)*(1.-py)
            minority = min(px,py,1.-px,1.-py)
            ok = bool(score>=.60 and minority>=.20 and score-chance>=.05 and score-blank>=.08)
            rows.append(dict(direction=j,horizon=h,pairs=len(p),hits=int((p==t).sum()),
                    predicted=int(p.sum()),observed=int(t.sum()),ctrl=int((p==off).sum()),
                    accuracy=score,chance=chance,minority=minority,passed=ok,
                    same=agree,balance=balance,median_deg=np.median(diff),
                    shape=shape,displaced=baseline,excess=shape-baseline))
    return rows


def decision(v):
    shared = all(r["same"]>=.70 and r["balance"]>=.2 for r in v)
    shape = all(r["excess"]>=.05 for r in v)
    one = all(r["passed"] for r in v if r["horizon"]==1)
    two = all(r["passed"] and r["pairs"]>=64 for r in v if r["horizon"]==2)
    return dict(shared=shared,shape=shape,one=one,two=two,joint=shared and shape and one and two)


def generate(stage,seed,g,idx,scale):
    n = int(g.max())+1
    d = signals(stage,seed,n)
    for name in ("map","independent","one_step","timer"):
        if name=="timer" and seed:
            continue
        a = np.deg2rad(scale)*d[name][g,idx]/HALF
        x = np.exp(1j*a[:,None,None]*np.array([1.,2.]))
        yield name,x
        if name=="map":
            yield "split",.5*(1+x*x)
            y = x.copy()
            y[:,:,1] = 1.
            yield "fundamental",y
            other = signals(stage+10830,seed,n)["map"][g,idx]
            v = np.deg2rad(scale)*other/HALF
            y = np.exp(1j*v[:,None,None]*np.array([1.,2.]))
            yield "separate",np.concatenate([x,y],axis=1)


def run():
    pin()
    sky,dirs,trials = [],[],[]
    for row,z,g,idx,b,first,lag in visits():
        info = dict(name=row.name,obsid=row.obsid,stage=row.stage)
        r = metrics(z,g,b,first,lag,22.5)
        sky.append(dict(**info,spins=len(z),**decision(r)))
        dirs.extend(dict(**info,**q) for q in r)
        for scale in SCALES:
            for seed in range(32):
                for name,x in generate(row.obsid,seed,g,idx,scale):
                    obs = metrics(z*x,g,b,first,lag,scale)
                    trials.append(dict(**info,scale=scale,seed=seed,generator=name,**decision(obs),
                                   mag1=float(np.median(abs(x[:,:,0]))),mag2=float(np.median(abs(x[:,:,1]))),
                                   same=np.mean([v["same"] for v in obs]),
                                   one_acc=np.mean([v["accuracy"] for v in obs[::2]]),
                                   two_acc=np.mean([v["accuracy"] for v in obs[1::2]])))
    return pd.DataFrame(sky),pd.DataFrame(dirs),pd.DataFrame(trials)


def summarize(t):
    flags = ["shared","shape","one","two","joint"]
    keys = ["name","scale","generator"]
    a = t[t.stage!="A"].groupby(keys+["seed"],as_index=False)[flags].all()
    q = a.groupby(keys,as_index=False)[flags].sum()
    return q.assign(trials=a.groupby(keys).size().to_numpy())


if __name__=="__main__":
    a,b,c = run()
    d = summarize(c)
    for key,v in zip(("sky","directions","trials","summary"),(a,b,c,d)):
        save(key,v,True)
    print(a.to_string(index=False))
    print(d[(d.generator.isin(["map","split"]))|(d.scale==22.5)].to_string(index=False))
