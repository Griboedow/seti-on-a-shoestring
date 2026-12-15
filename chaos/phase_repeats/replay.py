"""Piecewise-constant phase rotations on groups and wrapped angle errors on ideal signals."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SRC = HERE.parent/"phase_magnitude"
sys.path.insert(0,str(SRC))
from experiment import sample, evaluate, pin, PLAN, INPUT
from dynamics import signals

RATES = (1,2,4,6)
SIGMAS = (0,5,10,15,20,30,45,60,90)


def frozen(create=False):
    pin("plan.json",PLAN)
    pin("sources.json",INPUT)
    files = ("protocol.md","replay.py","../phase_magnitude/sources.json")
    digests = {key:hashlib.sha256((HERE/key).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
               for key in files}
    f = HERE/"plan.json"
    if create and not f.exists():
        f.write_text(json.dumps(digests,indent=2)+"\n",encoding="utf-8")
    assert digests==json.loads(f.read_text())


def groups(g,idx,z,m):
    ok = np.flatnonzero(idx%m==m-1)
    rows = ok[:,None]+np.arange(1-m,1)[None,:]
    assert np.all(g[rows]==g[ok,None])
    return g[ok],idx[ok]//m,z[rows].sum(axis=1)


def records(day,g,idx,z,m,sigma):
    n = len(g)
    out = []
    for seed in range(32):
        rng = np.random.default_rng([933490,day,seed])
        h = (z[:,0] if sigma<0 else np.exp(1j*np.deg2rad(sigma)*rng.normal(size=(n,2))))
        seq = signals(day,seed,int(g.max())+1)
        if seed==0 and sigma<0:
            seq["sky"] = np.zeros_like(seq["map"])
        for name,allphi in seq.items():
            if name=="timer" and sigma<0 and seed:
                continue
            phi = allphi[g,idx,None]
            tail = h*np.exp(1j*phi)
            result = evaluate(tail,z[:,1],g)
            a,b,c,d = result
            assert [(r["horizon"],r["direction"]) for r in result]==[(1,0),(1,1),(2,0),(2,1)]
            good1 = a["passed"] and b["passed"]
            good2 = c["passed"] and d["passed"]
            bits = int(np.sum((tail.sum(axis=1).imag>0)==(phi[:,0]>0))) if name!="sky" else -1
            out.append(dict(mjd=day,repeat=m,sd=sigma,seed=seed,generator=name,
                            n=n,correct=bits,n1=a["n"],n2=c["n"],hits1=a["hits"]+b["hits"],
                            hits2=c["hits"]+d["hits"],blank1=a["blank"]+b["blank"],
                            blank2=c["blank"]+d["blank"],one=good1,two=good2,both=good1 and good2))
    return out


def run():
    frozen()
    trials,angular = [],[]
    for day,frame,rank,data in sample():
        for m in RATES:
            g,idx,z = groups(frame,rank,data,m)
            for j in (0,1):
                a = np.angle(z[:,0,j])
                aa = abs(np.rad2deg(a))
                angular.append(dict(mjd=day,repeat=m,direction=j,n=len(a),within15=int((aa<=15.).sum()),
                                    median_deg=np.median(aa),resultant=abs(np.mean(np.exp(1j*a)))))
            trials.extend(records(day,g,idx,z,m,-1))
            if m==1:
                for s in SIGMAS:
                    trials.extend(records(day,g,idx,z,m,s))
    return pd.DataFrame(trials),pd.DataFrame(angular)


def summary(t):
    q = t[t.generator!="sky"].copy()
    q["acc1"] = q.hits1/(2*q.n1)
    q["acc2"] = q.hits2/(2*q.n2)
    q["bit"] = q.correct/q.n
    keys = ["repeat","sd","generator"]
    a = q.groupby(keys+["seed"],as_index=False).agg(
        one=("one","all"),both=("both","all"),acc1=("acc1","mean"),acc2=("acc2","mean"),
        bits=("bit","mean"),pairs=("n2","min"))
    b = a.groupby(keys,as_index=False).agg(
        seeds=("seed","size"),one=("one","sum"),both=("both","sum"),
        accuracy1=("acc1","mean"),accuracy2=("acc2","mean"),signs=("bits","mean"),minpairs=("pairs","min"))
    main = b[b.generator=="map"].copy()
    controls = b[b.generator!="map"].groupby(["repeat","sd"],as_index=False).both.max()
    main = main.merge(controls.rename(columns={"both":"max_control"}),on=["repeat","sd"])
    main["usable"] = (main.both>=24)&(main.max_control<=1)&(main.minpairs>=24)
    return b,main


def save(name,df):
    f = HERE/(name+".csv")
    if not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,rtol=1.e-8,atol=1.e-10)


if __name__=="__main__":
    if "--lock" in sys.argv:
        frozen(True)
        raise SystemExit
    t,a = run()
    b,c = summary(t)
    for name,q in (("trials",t),("angles",a),("controls",b),("sensitivity",c)):
        save(name,q)
    print(c.round(4).to_string(index=False))
    print(t[t.generator=="sky"].to_string(index=False))
    print(a.round(3).to_string(index=False))
