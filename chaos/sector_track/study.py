"""Compare local forecasts with a fixed origin on six predefined records and clocks."""
from pathlib import Path
import sys
import json
import numpy as np
from tracker import score,support,TAU
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"chime_grid"))
import search
from reduction import data,exposure
sys.path.insert(0,str(HERE.parent/"swing_track"))
from reconstruct import bin_time


def visits():
    yield from data()
    with np.load(HERE.parent/"swing_track"/"profiles.npz",allow_pickle=False) as b:
        for f in (8,4,1):
            x,off=bin_time(b["primary"],f)
            w,sd=exposure.weights(x,off)
            cut=exposure.split(w) if np.any(exposure.products(w)[2]) else len(w)//2
            yield "FRB20221022A_"+str(f),x,off,cut


def signals(x,off,sd,m,j):
    n=x.shape[1]
    search.N=n
    for mode,y,axis,k in search.cases(x,off,sd,m,j):
        if mode=="ideal":
            key,alpha=k,axis
            rng=np.random.default_rng([40219,3,m,j])
            rng.integers(2,size=(24,1,n+51))
            np.testing.assert_array_equal(key,rng.integers(m,size=(24,2,n))[:,:1])
            np.testing.assert_array_equal(alpha,rng.uniform(-np.pi,np.pi,size=(24,2,1)))
            jitter=np.deg2rad(rng.normal(size=(24,2,n)))
        yield mode,y,k
    err=np.angle(x*x.sum(axis=1,keepdims=True).conj())
    yield "slope",alpha+(TAU/m)*(1+1/31)*np.arange(n)+err,None
    yield "psk",alpha+(TAU/m)*(key+.5)+err,key
    six=np.resize(np.array([1.,2.,4.,8.,7.,5.])/9,n)
    yield "cycle",alpha+(TAU/m)*(key+six)+jitter,key


def compact(b):
    def item(s,v):
        if v.dtype==bool:
            return int(v.sum())
        return float(np.median(v))
    return {k:{s:item(s,v) for s,v in r.items()} for k,r in b.items()}


def evaluate(j,name,x,off,cut):
    w,sd=exposure.weights(x,off)
    reverse_cut=exposure.split(w[::-1]) if np.any(exposure.products(w)[2]) else len(w)//2
    coverage=[a[2] for a in support(w,cut)]
    rev=[a[2] for a in support(w[::-1],reverse_cut)]
    d=dict(cut=cut,reverse_cut=reverse_cut,coverage=coverage,reverse=rev,
           eligible=all(r["eligible"] for r in coverage),orders={})
    for m in (2,4,8):
        def replay(y,k=None):
            return score(y,w,cut,m,k)
        obs=replay(np.angle(x))
        blank=replay(np.angle(off))
        back=score(np.angle(x[:,::-1]),w[::-1],reverse_cut,m)
        sky={k:bool(r["passed"][0] and not blank[k]["passed"][0]
                    and not back[k]["passed"][0])
             for k,r in obs.items()}
        group=d["orders"][str(m)]=dict(sky=compact(obs),blank=compact(blank),
                      reversed=compact(back),candidate=sky,simulated={})
        for mode,y,k in signals(x,off,sd,m,j):
            result=replay(y,k)
            if mode=="full":
                for model,row in result.items():
                    for field in ("one_0","one_1","two_0","two_1"):
                        np.testing.assert_allclose(row[field],float(obs[model][field][0]),
                                                   rtol=0,atol=2e-8)
            # Apply the same control veto to potential recoveries at the supplied order.
            backtrial=score(y[...,::-1],w[::-1],reverse_cut,m) if any(
                row["passed"].any() for row in result.values()) else None
            for key,row in result.items():
                veto=backtrial[key]["passed"] if backtrial is not None else False
                row["accepted"]=row["passed"]&~np.asarray(veto)&~blank[key]["passed"]
            group["simulated"][mode]=compact(result)
    return d


def run(create=False):
    import hashlib
    for lock in ("plan","implementation"):
        for path,digest in json.loads((HERE/(lock+".json")).read_bytes()).items():
            b=(HERE/path).read_bytes()
            if not path.endswith(".npz"):
                b=b.replace(b"\r\n",b"\n")
            assert hashlib.sha256(b).hexdigest()==digest,path
    d={}
    for j,(name,x,off,cut) in enumerate(visits()):
        out=d[name]=evaluate(j,name,x,off,cut)
        if create:
            print(name,out["eligible"],[np.round(r["effective"],1).tolist() for r in out["coverage"]])
            for m,row in out["orders"].items():
                print(m, "full", [s["accepted"] for s in row["simulated"]["full"].values()],
                      "sky", list(row["candidate"].values()),flush=True)
    file=HERE/"trials.json"
    if create and not file.exists():
        file.write_bytes((json.dumps(d,indent=2,allow_nan=False)+"\n").encode())
    from audit import same
    same(d,json.loads(file.read_bytes()),tol=1e-8)
    return d


if __name__=="__main__":
    run("--create" in sys.argv)
