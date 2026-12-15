"""Calibrate each band independently before summing its relative phase measurement."""
import sys
import numpy as np
import pandas as pd
from ranges import HERE, SCR, AGE, DATES, BANDS, CHUNKS, NROWS, src, PLAN, folders, acquire, pin
from inference import compare, masks
import filters
import reduction as prior

CODE = ["plan.json","evaluate.py","inference.py","../reference_age/agreement.py",
        "../parallel_reference/reduction.py"]


def save(name,t):
    f = HERE/(name+".csv")
    if not f.exists():
        t.to_csv(f,index=False,lineterminator="\n",float_format="%.15g")
    pd.testing.assert_frame_equal(t,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,rtol=2.e-6,atol=2.e-8)


def window(day,freq):
    p = SCR/f"{day}_{freq}.npz"
    if not p.exists() or "--raw" in sys.argv:
        folders(freq)
        _,t,y = src.load(day,freq,CHUNKS,NROWS,offline=True)
        assert np.all(np.diff(t)>0)
        x = np.stack([y[:-1,:,prior.cut(day,k)] for k in ("prompt","near","blank")],axis=1)
        assert x.shape==(640,3,2,500)
        if not p.exists():
            np.savez(p,t=t,x=x)
        else:
            with np.load(p) as old:
                np.testing.assert_array_equal(x,old["x"])
                np.testing.assert_array_equal(t,old["t"])
        print(day,freq,x.shape,flush=True)
    with np.load(p) as old:
        return old["t"],old["x"]


def inputs(day):
    raw = [window(day,f) for f in BANDS]
    t = raw[0][0]
    for v,_ in raw:
        np.testing.assert_array_equal(t,v)
    near = np.diff(t)<.004001
    excluded = near.copy()
    excluded[1:] |= near[:-1]
    obs = pd.DataFrame(dict(mjd=day,index=np.arange(640),utc=t[:-1],excluded=excluded))
    return obs,np.stack([x for _,x in raw],axis=2)


def coordinates(x,tr,va):
    h = filters.matched(x[tr].astype(complex))
    v = filters.projections(x[va].astype(complex),h)
    return (v[:,:1].conj()*v[:,1:]).sum(axis=-1)


def score(day,obs,x):
    info,parts,example = [],[],{}
    for k in (4,12):
        for j,tr,va,shared in masks(obs,k):
            if k==12 and not example:
                example = dict(train=x[tr],test=x[va],mjd=day,frame=j)
            z = coordinates(x,tr,va)
            parts.append(z)
            for i in va:
                info.append(dict(mjd=day,k=k,frame=j,index=int(i),common=i in shared))
    return pd.DataFrame(info),np.concatenate(parts),example


def write(name,d):
    f = HERE/(name+".npz")
    if not f.exists():
        np.savez_compressed(f,**d)
    with np.load(f) as old:
        for k,v in d.items():
            np.testing.assert_allclose(v,old[k],atol=2.e-7,rtol=1.e-6)


def run():
    pin("plan.json",PLAN)
    pin("code.json",CODE,True)
    acquire(offline=True)
    observations = []
    results = []
    for day in DATES:
        obs,x = inputs(day)
        observations.append(obs)
        results.append(score(day,obs,x))
        del x
    save("layout",pd.concat(observations,ignore_index=True))
    info = pd.concat([r[0] for r in results],ignore_index=True)
    save("events",info)
    z = np.concatenate([r[1] for r in results])
    write("phase",dict(z=z))
    write("example",results[0][2])
    for name,d in zip(("budgets","decisions","signs","correlations"),compare(info,z.real)):
        save(name,d)
        if name in ("decisions","signs"):
            print(d.round(5).to_string(index=False),flush=True)


if __name__=="__main__":
    run()
