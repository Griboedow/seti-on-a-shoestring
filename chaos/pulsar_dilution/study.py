"""Matched controls and measured-background sensitivity without exposing synthetic labels."""
import csv
import json
import sys
import numpy as np
from acquire import HERE, OLD, PLAN, NAMES, pin, reduce, spans
from detect import Receiver, MODEL

sys.path.insert(0,str(HERE.parent/"sector_reference"))
from angles import fractions

TEST = ["intake.json","protocol.md","study.py","detect.py","../sector_reference/angles.py"]
MEASURED = ["implementation.json","ranges.json","profiles.npz"]
OUT = ["measurements.json","exposure.csv","metrics.csv","results.csv","summary.json"]
GRID = (.1,.2,.25,1/3,.4,.5,.75)
NTRIAL = 24


def rule(create=False):
    pin("intake.json",PLAN)
    pin("implementation.json",TEST,create)


def data(create=False,raw=False):
    rule()
    path = HERE/"profiles.npz"
    if create or raw:
        x = reduce()
        if create and not path.exists():
            np.savez_compressed(path,**x)
    pin("measurements.json",MEASURED,create)
    with np.load(path) as a:
        d = dict(a)
    if create or raw:
        assert set(d)==set(x)
        for k in d:
            np.testing.assert_array_equal(d[k],x[k])
    np.testing.assert_array_equal(d["rotation"],NAMES)
    np.testing.assert_array_equal(d["center"],[s[1] for s in spans()])
    with np.load(OLD/"profiles.npz") as a:
        # Only the earlier injection model and earlier receiver training enter.
        d = {k:np.concatenate([a[k][:48],v]) for k,v in d.items()}
    for k in ("off","x","intensity","endpoints"):
        assert d[k].shape==(100,2,448) and np.isfinite(d[k]).all()
    return d


def source(r,p):
    b = r.fraction(p,MODEL)
    return np.maximum(r.i,0)*b/np.maximum(abs(b),1.)


def models(trial,n=100,length=448):
    rng = np.random.default_rng([90213,69,trial])
    alpha = rng.uniform(-np.pi,np.pi)
    bits = rng.integers(2,size=(n,length+51))
    u = fractions(bits)
    k = rng.integers(2,size=(n,length))
    def wave(fraction,labels=k):
        return np.exp(1j*(alpha+np.pi*(fraction+labels)))[:,None]
    yield "message",wave(u)
    yield "uniform",wave(rng.random((n,length)))
    yield "psk",wave(.5)
    yield "different",np.concatenate([wave(u),wave(u,rng.integers(2,size=(n,length)))],axis=1)
    pairs = rng.random((n,length))
    pairs[:,1::2] = 2*pairs[:,::2]%1
    yield "pairs",wave(pairs)
    x = np.arange(length)[None]
    shift = rng.uniform(0,2*np.pi,size=(n,1))
    yield "sine",wave(np.sin(2*np.pi*x/17+shift),np.zeros_like(k))
    yield "alternating",wave(u,np.broadcast_to(x%2,k.shape))
    for period,num,den in [(5,3,31),(6,1,9),(10,1,1023),(31,0x5173a625,2**31-1)]:
        row = np.array([num*pow(2,j,den)%den for j in range(period)])/den
        start = rng.integers(period,size=(n,1))
        yield "cycle"+str(period),wave(row[(x+start)%period])


def table(name,rows,create):
    path = HERE/name
    if create and not path.exists():
        with path.open("w",newline="") as stream:
            out = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
    with path.open() as stream:
        for stored,new in zip(csv.DictReader(stream),rows,strict=True):
            assert list(stored)==list(new)
            for k,v in new.items():
                if isinstance(v,float):
                    np.testing.assert_allclose(float(stored[k]),v,rtol=2e-8,atol=2e-8)
                else:
                    assert stored[k]==("" if v is None else str(v)),(k,v,stored[k])


def aggregate(v):
    row = {}
    for k in v[0]:
        col = [q[k] for q in v]
        if isinstance(col[0],bool):
            row[k] = int(sum(col))
        elif col[0] is None:
            row[k] = None
        else:
            row[k] = float(np.median(col))
    return row


def compact(cases,create):
    scores,results = [],[]
    totals = {}
    for (name,f,method),rows in cases.items():
        key = dict(model=name,f=f,method=method,trials=len(rows))
        summary = aggregate([q[0] for q in rows])
        # A median of random phase angles is not a useful observable.
        del summary["mu"]
        keep = np.array([r[0]["passed"] for r in rows])
        initials = np.array([r[0]["before"] for r in rows])
        results.append(dict(**key,**summary,before_mask=np.packbits(initials).tobytes().hex(),
                            pass_mask=np.packbits(keep).tobytes().hex()))
        for part in ("A","B"):
            info = aggregate([r[1][part] for r in rows])
            # Use the most frequent maximizing lag, taking the earliest in a tie.
            info["peak"] = int(np.bincount([r[1][part]["peak"] for r in rows]).argmax())
            scores.append(dict(**key,group=part,**info))
        totals[name,f,method] = int(keep.sum())
    table("metrics.csv",scores,create)
    table("results.csv",results,create)
    return totals


def analyze(d,create=False):
    r = Receiver(d["intensity"],d["off"],d["endpoints"],d["channels"])
    exp = [dict(group=k,lag=l,**v) for k,x in r.exposure.items() for l,v in x.items()]
    table("exposure.csv",exp,create)
    p = d["x"].astype(complex)
    blank = d["off"].astype(complex)
    s = source(r,p)
    cases = {}
    def submit(name,f,obs):
        for method in ("centered","uncentered"):
            out = r.evaluate(obs,method=="centered")
            cases.setdefault((name,f,method),[]).append(out)
    submit("native",0,p)
    submit("blank",0,blank)
    submit("steady_blank",0,s+blank)
    for trial in range(NTRIAL):
        for name,wave in models(trial):
            for f in GRID if name=="message" else (.5,):
                delta = f*s*(wave-1)
                submit(name,f,p+delta)
                if name=="message":
                    submit("noise",f,s+delta+blank)
        if create and (trial+1)%6==0:
            print("Trials",trial+1,flush=True)
    total = compact(cases,create)
    def hits(name,f=.5,model="centered"):
        return total[name,f,model]
    supported = all(q.ok for q in r.groups.values())
    controls = ("uniform","psk","different","pairs","sine","cycle5","cycle6","cycle10")
    info = dict(coverage=supported,longitudes=int(r.longitudes.sum()),
                native=hits("native",0),lead=bool(hits("native",0) and not hits("blank",0) and not hits("steady_blank",0)),
                fractions=list(GRID),centered=[hits("message",f) for f in GRID],
                uncentered=[hits("message",f,"uncentered") for f in GRID],
                measured_blank=[hits("noise",f) for f in GRID],
                sensitivity=all(hits("message",f)>=18 and hits("message",f,"uncentered")<=2
                                for f in (1/3,.5)) if supported else None,
                controls=all(hits(k)<=2 for k in controls) if supported else None,
                alternating=hits("alternating"),cycle31=hits("cycle31"))
    from acquire import record
    record("summary.json",info,create)
    pin("results.json",OUT,create)
    return info


if __name__=="__main__":
    if "--lock" in sys.argv:
        rule(True)
    else:
        print(analyze(data(create=True),create=True))
