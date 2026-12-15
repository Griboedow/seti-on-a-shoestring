"""Keep both circular hands, all eight frequencies and each complex projection."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
AGE = HERE.parent/"reference_age"
sys.path.insert(0,str(AGE))
import filters
sys.path.pop(0)
SECTIONS = {"development":(640,2560),"confirmation":(3201,3393)}
DATES = (58245,58298)
FREQS = (302.,311.375,320.75,327.,333.25,342.625,352.,355.125)
FITS = ("separate","joint")


def pin(name,files,create=False):
    rec = {}
    for item in files:
        blob = (HERE/item).read_bytes()
        if not item.endswith(".npz"):
            blob = blob.replace(b"\r\n",b"\n")
        rec[item] = hashlib.sha256(blob).hexdigest()
    f = HERE/(name+".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==rec


def plan(create=False):
    pin("plan",["protocol.md","../band_diversity/protocol.md","../band_diversity/inference.py",
                "../reference_age/filters.py","../parallel_reference/reduction.py",
                "../reference_age/agreement.py"])
    pin("model_lock",["plan.json","responses.py","comparisons.py","implementation.md"],create)


def save(name,df,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.16g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=2.e-10,rtol=2.e-9)
    return df


def layout(day,section,t):
    lo,hi = SECTIONS[section]
    assert len(t)==hi-lo+2 and np.all(np.diff(t)>0)
    near = np.diff(t)<.004001
    excluded = near[1:]|near[:-1]
    frame = np.arange(hi-lo)//32
    pilot,test,fit = [np.zeros(hi-lo,bool) for _ in range(3)]
    frames = []
    for j in np.unique(frame):
        valid = np.flatnonzero((frame==j)&~excluded)
        if len(valid)>=24:
            train = valid[np.floor((np.arange(12)+.5)*len(valid)/12).astype(int)]
            pilot[train] = True
            if j>0 and pilot[frame==j-1].any():
                prev = np.flatnonzero(pilot & (frame==j-1))
                va = np.setdiff1d(valid,train)
                fit[prev] = True
                test[va] = True
                frames.append((j,prev,va))
    return pd.DataFrame(dict(mjd=day,index=np.arange(lo,hi),utc=t[1:-1],frame=frame,
                             excluded=excluded,pilot=pilot,trained=fit,test=test)),frames


def project(x,train,test):
    tr,va = x[train].astype(complex),x[test].astype(complex)
    def receiver(cal,data):
        h = filters.matched(cal)
        return filters.projections(data,h)
    separate = np.concatenate([receiver(tr[:,:,:,j:j+1],va[:,:,:,j:j+1]) for j in (0,1)],axis=3)
    joint = receiver(tr,va)
    return np.stack([separate,joint],axis=1)


def pack(section,create=False,raw=False):
    plan()
    p = HERE/(section+".npz")
    if create or raw:
        import gather
        dfs,values = [],[]
        for day in DATES:
            t,x = gather.inputs(day,section,raw=raw)
            assert x.shape==(len(t)-2,3,8,2,500)
            frame,groups = layout(day,section,t)
            assert groups
            dfs.append(frame)
            for _,tr,va in groups:
                values.append(project(x,tr,va))
            del x
        frame = save(section+"_layout",pd.concat(dfs,ignore_index=True),create)
        val = np.concatenate(values)
        if create and not p.exists():
            np.savez_compressed(p,values=val)
        with np.load(p) as f:
            saved = f["values"]
            # The arbitrary common phase of a matched filter can cancel after projection.
            assert saved.shape==val.shape
            np.testing.assert_allclose(saved,val,rtol=1.e-6,atol=1.e-6)
    with np.load(p) as f:
        y = f["values"]
    idx = pd.read_csv(HERE/(section+"_layout.csv"))
    test = idx[idx.test].reset_index(drop=True)
    assert y.shape==(len(test),2,3,8,2) and np.isfinite(y).all()
    return test,y
