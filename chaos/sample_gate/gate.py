"""Fixed exposure selector with no clean pilot frames in the message."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"reference_prediction"
sys.path.insert(0,str(OLD))
import laser
from archive import STARS
sys.path.pop(0)
WINDOW = np.lib.stride_tricks.sliding_window_view
BITS = (np.arange(32)[:,None]>>np.arange(4,-1,-1))&1
MASK = BITS[:,2].astype(bool)
K = [9,33,129]
REG = [.001,.03,.3]
COL = [0,1,3,4]


def lock(create=False):
    names = ["protocol.md","gate.py","experiment.py","../reference_prediction/laser.py",
             "../reference_prediction/predict.py","../reference_prediction/archive.py"]
    names.extend("../reference_prediction/"+s+".npz" for s in "ABC")
    rec = {}
    for name in names:
        b = (HERE/name).read_bytes()
        if not name.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        rec[name] = hashlib.sha256(b).hexdigest()
    f = HERE/"plan.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text()) == rec


def save(name,df,create=False):
    path = HERE/(name+".csv")
    if create and not path.exists():
        df.to_csv(path,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(path),check_dtype=False,
                                  check_exact=False,rtol=2.e-8,atol=2.e-8)
    return df


def feature(y):
    log = np.log(y)
    return log[...,COL]-log[...,2:3]


def gate(x,b,c):
    a = .5+c*(.5-b)
    return a*x[...,::2]+(1-a)*x[...,1::2]


def training(x,c):
    p = WINDOW(x,10)
    p = p[(np.isfinite(p)&(p>0)).all(axis=1)]
    return feature(gate(p[None,:,:],BITS[:,None,:],c))


def received(x,b,c):
    assert len(x)==2*len(b)
    pairs = x.reshape(-1,2)
    valid = (np.isfinite(pairs)&(pairs>0)).all(axis=1)
    z = gate(x,b,c)
    ix = WINDOW(valid,5).all(axis=1)
    return feature(WINDOW(z,5)[ix]),b[2:-2][ix]


def local(train,obs):
    x = train.reshape(-1,4)
    t = cKDTree(x)
    _,idx = t.query(obs,k=K[-1])
    votes = MASK[idx//train.shape[1]].cumsum(axis=1)
    return np.stack([np.sign(2*votes[:,k-1]-k) for k in K])


def normal(train,obs):
    center = train.mean(axis=1)
    u = train-center[:,None,:]
    cov = u.transpose(0,2,1)@u/(train.shape[1]-1)
    delta = obs[None,:,:]-center[:,None,:]
    out = []
    for r in REG:
        diag = np.trace(cov,axis1=1,axis2=2)*r/4+1.e-12
        m = cov+diag[:,None,None]*np.eye(4)
        d = np.sum((delta@np.linalg.inv(m))*delta,axis=2)
        logp = -.5*(d+np.linalg.slogdet(m)[1][:,None])
        out.append(np.sign(logsumexp(logp[MASK],axis=0)-logsumexp(logp[~MASK],axis=0)))
    return np.stack(out)


def evaluate(sections,messages,c,host,payload=False):
    train = training(sections[0],c)
    test = [received(x,b,c) for x,b in zip(sections[1:],messages,strict=True)]
    ns = [len(z) for z,_ in test]
    meta = dict(host=host,contrast=c,training=train.shape[1],calibration=ns[0],b=ns[1],c=ns[2])
    if train.shape[1]<256 or min(ns)<200:
        return [],meta,{}
    obs = np.vstack([v for v,_ in test])
    bits = np.concatenate([b for _,b in test])
    signs = 2*bits-1
    if c==0:
        local_votes = gauss_votes = np.zeros((3,len(bits)),dtype=int)
    else:
        local_votes = local(train,obs)
        gauss_votes = normal(train,obs)
    rows,details = [],{}
    for name,choices,votes in [("local",K,local_votes),("gaussian",REG,gauss_votes),
                                ("zero",[0],-np.ones((1,len(bits)),int))]:
        scores = .5*(1+votes*signs)
        parts = np.split(scores,np.cumsum(ns)[:-1],axis=1)
        means = np.column_stack([p.mean(axis=1) for p in parts])
        j = int(means[:,0].argmax())
        for h,q in enumerate(choices):
            rows.append(dict(host=host,contrast=c,method=name,parameter=q,selected=h==j,
                             cal=means[h,0],B=means[h,1],C=means[h,2]))
        if payload:
            details[name] = scores[j].astype(float)
    return rows,meta,details


if __name__=="__main__":
    lock(create="--lock" in sys.argv)
