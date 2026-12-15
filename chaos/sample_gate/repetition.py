"""Equal-duration complementary and constant schedules with isolated-word decisions."""
import hashlib
import json
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from gate import lock, HERE, OLD, K, REG, WINDOW, laser, STARS, save
from experiment import hosts

SCHEDULES = {"constant":np.array([[0,0,0,0,0,0],[1,1,1,1,1,1]]),
             "alternating":np.array([[0,1,0,1,0,1],[1,0,1,0,1,0]])}


def pin(create=False):
    lock()
    paths = ["plan.json","repetition.md","repetition.py","lab.csv","sky.csv"]
    out = {p:hashlib.sha256((HERE/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in paths}
    path = HERE/"repeat_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(out,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == out


def slices(x,overlap=False):
    a = WINDOW(x,12)[::1 if overlap else 12]
    return a[(np.isfinite(a)&(a>0)).all(axis=1)]


def sample(x,schedule):
    idx = np.arange(0,12,2)+schedule
    v = np.log(x[:,idx].transpose(1,0,2))
    q = np.diff(v,axis=-1)**2
    energy = q[:,:,::2].mean(axis=-1)-q[:,:,1::2].mean(axis=-1)
    return (v-v[:,:,2:3])[:,:,[0,1,3,4,5]],-np.sign(energy)


def local(train,obs):
    x = train.reshape(-1,5)
    y = np.repeat([-1,1],train.shape[1])
    d,idx = cKDTree(x).query(obs,k=132)
    out = []
    for k in K:
        r = d[:,k-1:k]
        earlier,same = d<r,d==r
        # Compare integer vote numerators. Scale tied votes by remaining places.
        num = ((earlier*y[idx]).sum(axis=1)*same.sum(axis=1)
               +(same*y[idx]).sum(axis=1)*(k-earlier.sum(axis=1)))
        for j in np.flatnonzero(same[:,-1]):
            e = ((x-obs[j])**2).sum(axis=1)
            t = np.partition(e,k-1)[k-1]
            num[j] = y[e<t].sum()*(e==t).sum()+y[e==t].sum()*(k-(e<t).sum())
        out.append(np.sign(num))
    return np.stack(out)


def normal(train,obs):
    u = train.mean(axis=1)
    q = train-u[:,None,:]
    cov = q.transpose(0,2,1)@q/(train.shape[1]-1)
    delta = obs[None,:,:]-u[:,None,:]
    out = []
    for r in REG:
        diag = np.trace(cov,axis1=1,axis2=2)*r/5+1.e-12
        m = cov+diag[:,None,None]*np.eye(5)
        z = np.sum((delta@np.linalg.inv(m))*delta,axis=2)+np.linalg.slogdet(m)[1][:,None]
        out.append(np.sign(z[0]-z[1]))
    return np.stack(out)


def metric(votes):
    return (.5+.5*votes*np.array([-1,1])[None,:,None]).mean(axis=(1,2))


def trial(sections,name):
    arrays = [slices(s,j==0) for j,s in enumerate(sections)]
    ns = list(map(len,arrays))
    allowed = ns[0]>=256 and ns[1]>=30 and min(ns[2:])>=40
    meta = dict(host=name,train=ns[0],cal=ns[1],B=ns[2],C=ns[3],eligible=allowed)
    if not allowed:
        return [],meta
    out = []
    for label,pat in SCHEDULES.items():
        train,_ = sample(arrays[0],pat)
        test,energy = sample(np.concatenate(arrays[1:]),pat)
        obs = test.reshape(-1,5)
        variants = [("local",K,local(train,obs).reshape(3,2,-1)),
                    ("gaussian",REG,normal(train,obs).reshape(3,2,-1)),
                    ("energy",[0],energy[None,:,:])]
        if name=="periodic":
            avg = sections[0].reshape(-1,256).mean(axis=0)
            reference = np.concatenate([slices(np.tile(avg,len(z)//256)) for z in sections[1:]])
            means,_ = sample(reference,pat)
            d = ((test[:,None,:,:]-means[None,:,:,:])**2).sum(axis=-1)
            variants.append(("known_phase",[256],np.sign(d[:,0]-d[:,1])[None,:,:]))
        for method,config,votes in variants:
            parts = np.split(votes,np.cumsum(ns[1:3]),axis=2)
            result = np.column_stack([metric(p) for p in parts])
            best = int(result[:,0].argmax())
            for j,opt in enumerate(config):
                out.append(dict(host=name,pattern=label,method=method,parameter=opt,chosen=j==best,
                                cal=result[j,0],B=result[j,1],C=result[j,2]))
    return out,meta


def sources(raw):
    if raw:
        x = laser.source()
        rng = np.random.default_rng(61403)
        gains = [np.exp(rng.normal(0,.01,len(s))) for s in x]
        for name,sections,_ in hosts(x):
            yield name,[v*g for v,g in zip(sections,gains)]
        for rate in [100,1000,10000]:
            rng = np.random.default_rng(2831+rate)
            yield "photon_"+str(rate),[rng.poisson(rate*s/x[0].mean())+.5 for s in x]
    with np.load(OLD/"A.npz") as a,np.load(OLD/"B.npz") as b,np.load(OLD/"C.npz") as c:
        for k in STARS:
            for ending in ("sap","pdc"):
                name = f"{k}_{ending}"
                yield name,[a[name][:4096],a[name][4096:],b[name],c[name]]


def run(create=False,raw=True):
    pin()
    rows,summary = [],[]
    for name,seq in sources(raw):
        r,m = trial(seq,name)
        rows.extend(r)
        summary.append(m)
    for name,df in [("repeat",pd.DataFrame(rows)),("exposure",pd.DataFrame(summary))]:
        if raw:
            save(name,df,create)
        else:
            old = pd.read_csv(HERE/(name+".csv"))
            sel = old[old.host.isin(df.host)].reset_index(drop=True)
            pd.testing.assert_frame_equal(sel,df,check_exact=False,check_dtype=False,
                                          rtol=1.e-8,atol=1.e-8)
    return pd.DataFrame(rows)


if __name__=="__main__":
    if "--lock" in sys.argv:
        pin(create=True)
    else:
        df = run(True)
        z = df[df.chosen & ~df.host.str.startswith("surrogate")]
        print(z[(z.host=="laser") | ((z.pattern=="alternating") & (z.method=="local"))].to_string(index=False))
