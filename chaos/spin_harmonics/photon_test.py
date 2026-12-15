"""Assign latent paths photon by photon and read a magnitude statistic in the other detectors."""
import hashlib
import json
import sys
import numpy as np
import pandas as pd
import reader as r
from moments import HERE, OLD, pin, photons, fold, save

FILES = ["plan.json","moments.npz","visits.csv","photon_test.md","photon_test.py","summary.csv"]


def locked(create=False):
    pin()
    d = {}
    for key in FILES:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        d[key] = hashlib.sha256(b).hexdigest()
    f = HERE/"photon_lock.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d==json.loads(f.read_text())


def paths(row):
    t,det,gtis = photons(row)
    p0 = fold.P0[row.name]
    data = pd.read_csv(OLD/(row.stage+"_blocks.csv"))
    data = data[(data.obsid==row.obsid)&(data.usable==1)]
    rng = np.random.default_rng([row.obsid,81244])
    records,allz = [],[]
    for block in data.itertuples():
        lo,hi = gtis[block.gti]
        edges = np.linspace(lo,hi,int(np.ceil((hi-lo)/(160*p0)))+1)
        j = np.argmin(abs(edges-block.start))
        a,b = np.searchsorted(t,edges[j:j+2])
        p = p0/(1+np.linspace(-.003,.003,121)[block.frequency_index])
        phase = (t[a:b]-edges[j])/p-block.phase_shift
        valid = (phase>=0)&(phase<block.spins)
        phi = phase[valid]
        slot = phi.astype(int)*2+det[a:b][valid]
        x = np.exp(2j*np.pi*(phi%1))
        def total(y):
            z = np.bincount(slot,y.real,minlength=2*block.spins)
            z = z+1j*np.bincount(slot,y.imag,minlength=2*block.spins)
            return z.reshape(-1,2)
        allz.append(np.stack((total(x),total(x*x)),axis=-1))
        q = []
        for seed in range(8):
            use = rng.integers(2,size=len(x),dtype=np.int8)
            q.append(np.stack((total(x*use),total(x*x*use)),axis=-1))
        records.append(np.stack(q))
    with np.load(HERE/"moments.npz") as f:
        np.testing.assert_allclose(np.concatenate(allz),f["z"+str(row.obsid)],atol=1.e-9,rtol=1.e-10)
    return np.concatenate(records,axis=1)


def generate(create=False):
    locked()
    values = {}
    for row in pd.read_csv(OLD/"selection.csv").itertuples():
        values[str(row.obsid)] = paths(row)
    f = HERE/"paths.npz"
    if create and not f.exists():
        np.savez_compressed(f,**values)
    with np.load(f) as old:
        for k,v in values.items():
            np.testing.assert_allclose(v,old[k],atol=1.e-9,rtol=1.e-10)


def classify(z,n,b,first,scale):
    phi = np.rad2deg(abs(r.relative(z,b,first)[:,:,0]))
    y = abs(z[:,:,1])/n
    size = np.diff(np.r_[first,len(b)])
    y /= (np.add.reduceat(y,first,axis=0)/size[:,None])[b]
    values,counts = [],[]
    for j in (0,1):
        high,low = phi[:,j]>=.8*scale,phi[:,j]<=.5*scale
        counts.extend([int(high.sum()),int(low.sum())])
        values.append(y[high,1-j].mean()/y[low,1-j].mean() if high.any() and low.any() else np.nan)
    verdict = "unclear"
    if min(counts)>=50:
        if max(values)<=.90:
            verdict = "split"
        elif min(values)>.90:
            verdict = "rigid"
    return dict(high_even=counts[0],low_even=counts[1],high_odd=counts[2],low_odd=counts[3],
                ratio_even=values[0],ratio_odd=values[1],verdict=verdict)


def run():
    locked()
    sky,allrows = [],[]
    with np.load(HERE/"paths.npz") as f,np.load(HERE/"moments.npz") as original:
        for row,z,g,idx,b,first,lag in r.visits():
            info = dict(name=row.name,obsid=row.obsid,stage=row.stage)
            s = f[str(row.obsid)]
            n = original["n"+str(row.obsid)]
            assert n.min()>0 and s.shape==(8,*z.shape)
            sky.append(dict(**info,**classify(z,n,b,first,22.5)))
            for seed in range(8):
                for scale in (22.5,45.):
                    name,x = next(r.generate(row.obsid,seed,g,idx,scale))
                    assert name=="map"
                    mix = z+(x*x-1.)*s[seed]
                    mean = .5*(1+x*x)*z
                    v = n[:,:,None]*(x.imag**2)
                    ratio = (abs(mix-mean)**2).sum()/v.sum()
                    for kind,q in (("rigid",x*z),("split",mix)):
                        stats = classify(q,n,b,first,scale)
                        scores = r.decision(r.metrics(q,g,b,first,lag,scale))
                        allrows.append(dict(**info,seed=seed,scale=scale,kind=kind,**stats,
                                    correct=stats["verdict"]==kind,phase=scores["joint"],
                                    variance_ratio=ratio if kind=="split" else np.nan))
    return pd.DataFrame(sky),pd.DataFrame(allrows)


def summarize(t):
    keys = ["name","scale","kind"]
    q = t[t.stage!="A"].groupby(keys+["seed"],as_index=False)[["correct","phase"]].all()
    return q.groupby(keys,as_index=False)[["correct","phase"]].sum()


if __name__=="__main__":
    if "--lock" in sys.argv:
        locked(True)
        raise SystemExit
    generate(True)
    a,t = run()
    b = summarize(t)
    for k,q in (("raw_angles",a),("photon_trials",t),("photon_summary",b)):
        save(k,q,True)
    print(a.round(3).to_string(index=False))
    print(b.to_string(index=False))
    print(t.variance_ratio.describe())
