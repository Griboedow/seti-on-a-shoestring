"""Kepler fixed-phase window test and acquisition on simulated gates."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"reference_prediction"
MV = 8153411
KICS = (MV,7446357,7659570)
WIN = np.lib.stride_tricks.sliding_window_view
SCHEDULES = [("alt",1.),("alt",.5),("alt",.25),("constant",1.),
             ("independent",1.),("reset",1.),("alt",0.)]


def lock(create=False):
    names = ["protocol.md","window.py","../reference_prediction/sample.csv",
             "coverage.md","plan_initial.json","window_initial.py"]
    names.extend(f"../reference_prediction/{s}_files.csv" for s in "ABC")
    record = {n:hashlib.sha256((HERE/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
              for n in names}
    path = HERE/"coverage_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(record,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == record


def keep(name,df,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=1.e-10)
    return df


def extraction(fetch=False):
    sample = pd.read_csv(OLD/"sample.csv")
    records,series = [],{}
    for s in "ABC":
        info = pd.read_csv(OLD/(s+"_files.csv")).set_index("kic")
        for kic in KICS:
            row = sample[(sample.stage==s)&(sample.kic==kic)].iloc[0]
            p = OLD/"scratch"/row["product"]
            sha = info.at[kic,"sha256"]
            assert p.name == info.at[kic,"product"]
            if fetch and not p.exists():
                r = requests.get(row.url,timeout=(15,60))
                r.raise_for_status()
                assert hashlib.sha256(r.content).hexdigest()==sha
                p.parent.mkdir(exist_ok=True)
                p.write_bytes(r.content)
            assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
            with fits.open(p,memmap=False) as f:
                assert f[0].header["KEPLERID"]==kic
                t = f[1].data[8192:]
                cad = t["CADENCENO"].astype(int)
                assert np.all(np.diff(cad)==1) and cad[0]==8192+info.at[kic,"first_cadence"]
                data = np.array([t["SAP_FLUX"],t["PDCSAP_FLUX"]],np.float32)
                good = ((t["SAP_QUALITY"]==0)&np.isfinite(t["TIME"])&
                        (np.isfinite(data)&(data>0)).all(axis=0))
                assert np.all(np.diff(t["TIME"][good])>0)
                data[:,~good] = np.nan
                series[f"{kic}_{s}"] = data
                records.append(dict(kic=kic,month=s,first=int(cad[0]),ticks=len(cad),
                                    usable=int(good.sum()),sha256=sha))
    return pd.DataFrame(records),series


def load(create=False,raw=False,fetch=False):
    lock()
    path = HERE/"series.npz"
    if create or raw or fetch:
        df,series = extraction(fetch)
        keep("observations",df,create)
        if create and not path.exists():
            np.savez_compressed(path,**series)
        with np.load(path) as old:
            assert set(old.files)==set(series)
            for k,y in series.items():
                np.testing.assert_array_equal(old[k],y)
    with np.load(path) as f:
        out = {}
        for r in pd.read_csv(HERE/"observations.csv").itertuples():
            y = f[f"{r.kic}_{r.month}"].astype(float)
            assert y.shape==(2,r.ticks)
            assert np.isfinite(y).all(axis=0).sum()==r.usable
            out[r.kic,r.month] = (r.first,y)
    return out


def ratio(a,b):
    return np.divide(a-b,a+b,out=np.zeros_like(a),where=a+b!=0)


def boundaries(x):
    e = np.diff(np.log(x),axis=-1)**2
    return ratio(e[...,0],e[...,1])*ratio(e[...,4],e[...,3])


def contrast(y,min_groups=30):
    # Shape (2, chunks, nominal starts, phase, time). Equal masks at all phases.
    chunks = y[:,:360*(y.shape[1]//360)].reshape(2,-1,360)
    groups = WIN(chunks,11,axis=-1)[:,:,::6,:]
    valid = np.isfinite(groups).all(axis=(0,3))
    n = valid.sum(axis=1)
    sel = n>=min_groups
    v = boundaries(WIN(groups[:,sel],6,axis=-1))
    v = np.where(valid[sel][None,:,:,None],v,0).sum(axis=2)/n[sel][None,:,None]
    return v-v.mean(axis=2,keepdims=True),n[sel]


def rolled(v,key):
    # The same control phase is used for SAP and PDC.
    rng = np.random.default_rng(key)
    offsets = rng.integers(6,size=(999,v.shape[1]))
    a = np.arange(v.shape[1])
    controls = np.stack([v[:,a,(offsets+i)%6].mean(axis=-1) for i in range(6)],axis=-1)
    return v.mean(axis=1),controls


def analyze(months,seed,target=None,min_groups=30):
    rows = []
    for j,s in enumerate("ABC"):
        v,n = contrast(months[s],min_groups)
        assert len(n)>=1
        z,c = rolled(v,[*seed,j])
        if j==0:
            anchor = int(z[0].argmax())
            if target is None:
                target = anchor
        for a,label in enumerate(["sap","pdc"]):
            peak = int(z[a].argmax())
            maximum = c[a].max(axis=1)
            pmax = (1+np.sum(maximum>=z[a,peak]))/1000
            rank = (1+np.sum((maximum if j==0 else c[a,:,anchor])>=z[a,anchor]))/1000
            ptarget = (1+np.sum(c[a,:,target]>=z[a,target]))/1000
            rows.append(dict(month=s,flux=label,chunks=len(n),groups=int(n.sum()),
                             anchor=anchor,peak=peak,rank=rank,pmax=pmax,target=target,
                             ptarget=ptarget,passed=(len(n)>=30 and peak==anchor and rank<=.01),
                             **{f"phase{i}":x for i,x in enumerate(z[a])}))
    return rows


def sky(series,create=False):
    results = []
    target = None
    for k in KICS:
        months = {}
        for s in "ABC":
            t,y = series[k,s]
            months[s] = y[:,(-t)%6:]
        rows = analyze(months,[63242,k],target)
        if k==MV:
            target = rows[0]["anchor"]
        results.extend(dict(kic=k,**r) for r in rows)
    return keep("clock",pd.DataFrame(results),create)


def inject(y,mode,c,trial,j):
    rng = np.random.default_rng([9181,trial,j])
    n = y.shape[-1]//2
    i = np.arange(n)
    phase = trial%6
    if mode=="reset":
        phase = rng.integers(6,size=(n+359)//360)[i//360]
    w = (i-phase)//6+1
    bits = rng.integers(2,size=w.max()+1)[w]
    code = bits if mode=="constant" else (bits+(i-phase)%2)%2
    if mode=="independent":
        code = rng.integers(2,size=n)
    weight = .5+c*(.5-code)
    out = weight*y[:,:2*n:2]+(1-weight)*y[:,1:2*n:2]
    acc = np.full(2,np.nan)
    if mode in ["constant","alt"]:
        start = np.arange(phase,n-5,6)
        blocks = WIN(out,6,axis=1)[:,start,:]
        ok = np.isfinite(blocks).all(axis=(0,2))
        e = np.diff(np.log(blocks[:,ok]),axis=2)**2
        d = e[:,:,::2].mean(axis=2)-e[:,:,1::2].mean(axis=2)
        acc = (.5+.5*np.sign(d)*(1-2*bits[start[ok]])).mean(axis=1)
    return out,acc


def sensitivity(series,create=False):
    rows = []
    for mode,c in SCHEDULES:
        for i in range(24):
            months,accuracy = {},{}
            for j,s in enumerate("ABC"):
                t,x = series[MV,s]
                months[s],a = inject(x[:,(-t)%12:],mode,c,i,j)
                accuracy[s+"_sap"],accuracy[s+"_pdc"] = a
            r = analyze(months,[71821,i],min_groups=10)
            true_phase = i%6 if mode in ("constant","alt") and c>0 else -1
            right = r[0]["anchor"]==true_phase
            ok = [z["passed"] for z in r]
            rows.append(dict(pattern=mode,contrast=c,trial=i,scheduled=true_phase,
                             anchor=r[0]["anchor"],min_chunks=min(z["chunks"] for z in r),
                             acquired=right and all(ok[:2]),transfer=right and all(ok[2:]),
                             blind=all(ok),exact=right and all(ok),
                             **{z["month"]+"_"+z["flux"]+"_rank":z["rank"] for z in r},
                             **accuracy))
    return keep("injections",pd.DataFrame(rows),create)


if __name__=="__main__":
    if "--lock" in sys.argv:
        lock(True)
    elif "--simulate" in sys.argv:
        df = sensitivity(load(True,fetch="--fetch" in sys.argv),True)
        print(df.groupby(["pattern","contrast"])[["acquired","transfer","blind","exact"]].sum())
        print(df.groupby(["pattern","contrast"])[["A_sap","B_sap","C_sap"]].mean())
    elif "--sky" in sys.argv:
        print(sky(load(),True).iloc[:,:12].to_string(index=False))
