"""Build paired, contiguous measurements with physical zero points kept separate."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PARK = HERE.parent/"parkes_count"
OH = HERE.parent/"maser_phase_control"
XRAY = HERE.parent/"spin_harmonics"
FRB = HERE.parent/"source_phase"
sys.path.insert(0,str(FRB))
import intensity as frb
sys.path.pop(0)
TARGETS = ("J0953","W3","NRT","Her_X-1","Cen_X-3")
AMPLITUDES = ((4,16),(15,45),(15,45),(10,30),(10,30))


def pin(name,files,create=False):
    rec = {}
    for item in files:
        b = (HERE/item).read_bytes()
        if not item.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        rec[item] = hashlib.sha256(b).hexdigest()
    f = HERE/(name+".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==rec


def plan(create=False):
    files = ["protocol.md","phases.py","scan.py","../repeat_link/lag.py",
             "../parkes_count/gates.npz","../parkes_count/template.csv",
             "../source_phase/intensity.py","../spin_harmonics/moments.npz",
             "../spin_harmonics/visits.csv"]
    files.extend(f"../maser_phase_control/{s}_{f}.npz" for s in "ABC" for f in ("W3","HIP9480"))
    pin("plan",files,create)


def parkes():
    with np.load(PARK/"gates.npz") as f:
        centers,base = f["centers"],f["mean"]
        i = centers[:,None]+np.arange(-192,193)
        total = f["offsum"]-base[(i-768)//2048].sum(axis=1)-base[(i+768)//2048].sum(axis=1)
        w = pd.read_csv(PARK/"template.csv").weight.to_numpy()[144:241]
        series = []
        for label,delay in [("on",0),("control",500)]:
            x = f[label]-base[(i+delay)//2048]-(total/770)[:,None,:]
            v = np.lib.stride_tricks.sliding_window_view(x[:3900],97,axis=1)
            smooth = np.einsum("ntck,k->ntc",v[:,64:225],w,optimize=True)
            out = smooth.argmax(axis=1)-80
            series.append(out.reshape(3,1300,2))
    yield from ((s,a,[b]) for s,a,b in zip("ABC",*series,strict=True))


def three(c):
    w = c/np.maximum(abs(c),1.e-24)
    return w[...,:4]*w[...,8:]*w[...,4:8].conj()**2


def maser():
    zero = {}
    for s in "ABC":
        series = []
        for field,j in [("W3",0),("W3",1),("HIP9480",0)]:
            with np.load(OH/f"{s}_{field}.npz") as f:
                z = f["cross"][:,j]
            key = field,j
            if s=="A":
                zero[key] = three(z[:96].mean(axis=0))
                z = z[96:]
            v = z[:4*(len(z)//4)].reshape(-1,4,12).mean(axis=1)
            a = three(v)*zero[key].conj()
            series.append(a.reshape(-1,2,2).sum(axis=1))
        yield s,series[0],series[1:]


def reduce_nrt():
    rows = {}
    for k,x,meta in frb.load():
        start,stop = frb.OFF[k]
        lo,hi = frb.span(k)
        left = lo+(hi-lo-1875)//2
        assert left=={"B1":937,"B2":937,"B3":3437}[k]
        assert stop-start>=3000 and start>=left+1875
        a = x[:3,:,start:start+1125].astype(float)
        z = x[1].astype(float)+1j*x[2]
        z -= (a[1]+1j*a[2]).mean(axis=1,keepdims=True)
        for i,g in enumerate(frb.bands(k)):
            v = (z[g]/a[0,g].std(axis=1,keepdims=True)).sum(axis=0)
            rows[k+"_"+str(i)] = np.stack([v[left:left+1875],v[stop-1875:stop]])
        rows[k+"_sha256"] = np.array(meta["archive"])
    return rows


def bursts(create=False,raw=False):
    f = HERE/"linear.npz"
    if create or raw:
        y = reduce_nrt()
        if create and not f.exists():
            np.savez_compressed(f,**y)
        with np.load(f) as old:
            for k,v in y.items():
                if v.dtype.kind=="U":
                    assert old[k]==v
                else:
                    np.testing.assert_allclose(old[k],v,rtol=1.e-8,atol=1.e-8)
    with np.load(f) as data:
        for i,s in enumerate("ABC"):
            x = np.stack([data[f"B{i+1}_{j}"] for j in [0,1]],axis=-1)
            assert x.shape==(2,1875,2)
            yield s,x[0],[x[1]]


def spins(target):
    visits = pd.read_csv(XRAY/"visits.csv")
    with np.load(XRAY/"moments.npz") as f:
        for v in visits[visits.name==target].itertuples():
            key = str(v.obsid)
            z,n,b = (f[k+key] for k in ("z","n","b"))
            blocks,num = np.unique(b,return_counts=True)
            ids = np.flatnonzero(b==blocks[num.argmax()])
            assert (np.diff(ids)==1).all() and (n[ids]>0).all()
            yield v.stage,z[ids,:,0],[n[ids].astype(float)]


def record(i,create=False,raw=False):
    if i==0:
        gen = parkes()
    elif i==1:
        gen = maser()
    elif i==2:
        gen = bursts(create,raw)
    else:
        gen = spins(TARGETS[i])
    rows = list(gen)
    for s,x,ctls in rows:
        assert all(y.shape==x.shape and np.isfinite(y).all() for y in [x,*ctls])
    return rows


def bits(x,i,offset=0):
    if not np.iscomplexobj(x):
        y = x+offset
        return (y>np.median(y,axis=0)).astype(np.int8)
    y = x*np.exp(1j*np.deg2rad(offset)*(2 if i in (1,2) else 1))
    if i!=1:
        y *= y.sum(axis=0).conj()
    return (y.imag>0).astype(np.int8)
