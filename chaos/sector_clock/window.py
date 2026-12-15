"""Reduce the reserved event and set split times using intensity alone."""
from pathlib import Path
import sys
import json
import hashlib
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"chime_grid"))
import reduction
from audit import same

NAMES=("FRB20190411C","FRB20221022A","FRB20190617A")


def pin(key):
    for k,digest in json.loads((HERE/(key+".json")).read_bytes()).items():
        b=(HERE/k).read_bytes()
        if not k.endswith((".npz",".png")):
            b=b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest()==digest,k


def cut(i):
    y=i[0]-i[1].mean(axis=-1,keepdims=True)
    smoothed=np.convolve(np.reshape(y,(-1,1536)).sum(axis=0),np.ones(32)/32,"same")
    s=np.maximum(smoothed,0).cumsum()
    assert s[-1]>0
    return 1+int(np.searchsorted(s,.4*s[-1]))


def profiles():
    with np.load(HERE/"profiles.npz",allow_pickle=False) as b:
        yield NAMES[0],*b["p"],cut(b["i"])
    with np.load(HERE.parent/"swing_track"/"profiles.npz",allow_pickle=False) as b:
        yield NAMES[1],*b["primary"],cut(b["i"])
    with np.load(HERE.parent/"chime_grid"/"profiles.npz",allow_pickle=False) as b:
        yield NAMES[2],*b[NAMES[2]+"_p"],cut(b[NAMES[2]+"_i"])


def extract(f):
    try:
        i,p,d=reduction.reduce_file(f,233.714)
    except ValueError as exc:
        if not str(exc).startswith("Insufficient common interval"):
            raise
        print("Primary exposure missing.",exc,flush=True)
        strict=reduction.common
        def combined(ds,indices,shifts,trim):
            l,r,pos=[],[],[]
            empty=interrupted=0
            for j in range(0,len(ds),6):
                a=np.isfinite(ds[j:j+6]).all(axis=1)
                for k in np.flatnonzero(indices[j:j+6]):
                    t=a[k]
                    if not t.any():
                        empty+=1
                        continue
                    u,v=t.argmax(),len(t)-t[::-1].argmax()
                    if not t[u:v].all():
                        interrupted+=1
                        continue
                    l.append(int(u+shifts[j+k]+trim))
                    r.append(int(v+shifts[j+k]-trim))
                    pos.append(j+k)
            a,b=np.array(l),np.array(r)
            starts=np.unique(a)
            counts=((a[:,None]<=starts)&(b[:,None]>=starts+35537)).sum(axis=0)
            lo=int(starts[counts.argmax()])
            select=(a<=lo)&(b>=lo+35537)
            assert select.any()
            return np.array(pos)[select],lo,lo+35537,dict(empty=empty,interrupted=interrupted,
                omitted=int((~select).sum()),secondary=True,strict_interval=[max(l),min(r)])
        try:
            reduction.common=combined
            i,p,d=reduction.reduce_file(f,233.714)
        finally:
            reduction.common=strict
    return i,p,d


def main(create=False):
    import h5py
    import acquire
    pin("forecast")
    pin("design")
    acquire.check()
    with h5py.File(acquire.FILE,"r") as f:
        i,p,d=extract(f)
    fn=HERE/"profiles.npz"
    if create and not fn.exists():
        np.savez_compressed(fn,i=i,p=p)
    with np.load(fn,allow_pickle=False) as b:
        for k,r in (("i",i),("p",p)):
            np.testing.assert_allclose(r,b[k],atol=1e-7,rtol=1e-8)
    d["splits"]={name:t for name,_,_,t in profiles()}
    dst=HERE/"window.json"
    if create and not dst.exists():
        dst.write_bytes((json.dumps(d,indent=2,allow_nan=False)+"\n").encode())
    same(d,json.loads(dst.read_bytes()),tol=1e-8)
    print("Used",d["used"],"secondary",d.get("secondary",False),"cuts",d["splits"])


if __name__=="__main__":
    main("--create" in sys.argv)
