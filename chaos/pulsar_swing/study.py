"""Fixed primary and diagnostic tracks, sign alternatives and sensitivity."""
import csv
import json
import sys
import numpy as np
from reduce import N, NT, PULSES, HERE, data, weights, rule, pin
from receiver import Match, phase_span, joint, METHODS, M, SEG

sys.path.insert(0,str(HERE.parent/"sector_reference"))
from angles import fractions

TEST = ["protocol.json","receiver.py","study.py"]
OUTPUT = ["implementation.json","measurements.json","exposure.json","span.csv","tracks.csv",
          "replay.csv","decisions.csv","conclusion.json"]
NTRIAL = 24


def trials(y):
    rng = np.random.default_rng([90213,M])
    shape = (NTRIAL,len(PULSES),1,N)
    u = fractions(rng.integers(2,size=(*shape[:-1],N+51)))
    k = rng.integers(2,size=shape)
    alpha = rng.uniform(-np.pi,np.pi,size=(NTRIAL,1,2,1))
    angle = np.pi*(k+u)
    base = y[None]+alpha
    yield "full",base+angle,k
    noise = np.deg2rad(rng.normal(size=(*shape[:2],2,N)))
    yield "ideal",alpha+angle+noise,k
    second = rng.integers(2,size=shape)
    yield "different",base+np.pi*(np.concatenate([k,second],axis=2)+u),None
    yield "independent",base+np.pi*(k+rng.random(size=(*shape[:2],2,N))),k
    yield "single",base+np.pi*u,np.zeros_like(k)
    yield "psk",base+np.pi*(k+.5),k
    alt = np.broadcast_to(np.arange(N)%2,shape)
    yield "alternating",base+np.pi*(alt+u),alt
    yield "slope",base+np.pi*(1+1/31)*np.arange(N),None
    cycle = np.resize(np.array([1.,2.,4.,8.,7.,5.])/9,N)
    yield "cycle",base+np.pi*(k+cycle),k
    yield "half",base+np.angle(1+np.exp(1j*angle)),k


def summarize(name,scores):
    rows = []
    for model in METHODS:
        for portion in SEG:
            rec = scores[model][portion]
            row = dict(track=name,method=model,group=portion,trials=len(rec["passed"]))
            for k,v in rec.items():
                row[k] = int(v.sum()) if v.dtype==bool else float(np.median(v))
            rows.append(row)
    return rows


def decision(name,scores,blank,back):
    rows = []
    for model in METHODS:
        both = joint(scores,model)
        veto = joint(blank,model)|joint(back,model)
        ok = both&~veto
        rows.append(dict(track=name,method=model,trials=len(both),both=int(both.sum()),
                         blank=int(joint(blank,model).sum()),reverse=int(joint(back,model).sum()),
                         vetoed=int((both&veto).sum()),accepted=int(ok.sum()),
                         mask=np.packbits(ok).tobytes().hex()))
    return rows


def table(name,rows,create=False):
    path = HERE/name
    keys = list(dict.fromkeys(k for r in rows for k in r))
    if create and not path.exists():
        with path.open("w",newline="") as stream:
            out = csv.DictWriter(stream,fieldnames=keys,lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
    with path.open() as stream:
        for expected,new in zip(csv.DictReader(stream),rows,strict=True):
            assert list(expected)==keys
            for key,stored in expected.items():
                x = new.get(key,"")
                if isinstance(x,float):
                    np.testing.assert_allclose(float(stored),x,rtol=1e-8,atol=2e-8)
                else:
                    assert str(x)==stored,(name,key,stored,x)


def json_table(name,x,create):
    path = HERE/name
    if create and not path.exists():
        path.write_bytes((json.dumps(x,indent=2,allow_nan=False)+"\n").encode())
    def match(a,b):
        if isinstance(a,dict):
            assert set(a)==set(b)
            for k in a:
                match(a[k],b[k])
        elif isinstance(a,float):
            np.testing.assert_allclose(a,b,rtol=1e-8,atol=2e-8)
        else:
            assert a==b
    match(x,json.loads(path.read_bytes()))


def compare(d,create=False):
    x,blank = [d[k].astype(complex) for k in ("x","off")]
    no_rotation = x.real+1j*d["bare_u"].astype(float)
    native = np.angle(x)
    w = weights(d)
    span,_ = phase_span(x,w)
    table("span.csv",span,create)
    exp,results,decisions,replays = {},[],[],[]
    for name in ("strict","all","bare","primary"):
        wt = weights(d,name) if name in ("strict","all") else w
        direct,reverse = Match(wt),Match(wt[:,::-1])
        exp[name] = dict(direct=direct.exposure,reverse=reverse.exposure)
        obs = native if name!="bare" else np.angle(no_rotation)
        sky = direct.evaluate(obs)
        off = direct.evaluate(np.angle(blank))
        back = reverse.evaluate(obs[...,::-1])
        for kind,scores in (("sky",sky),("blank",off),("reverse",back)):
            results.extend(summarize(name+"_"+kind,scores))
        decisions.extend(decision(name,sky,off,back))
    # At this point direct, reverse, sky and off all refer to the primary weights.
    json_table("exposure.json",exp,create)
    table("tracks.csv",results,create)
    if create:
        print("Support",direct.exposure,flush=True)
        print("PA",span,flush=True)
    for name,y,truth in trials(native):
        now = direct.evaluate(y,truth)
        if name=="full":
            for model in METHODS:
                for part in SEG:
                    for key in ("one","two"):
                        np.testing.assert_allclose(now[model][part][key],sky[model][part][key][0],
                                                   rtol=0,atol=2e-8)
        back = reverse.evaluate(y[...,::-1])
        replays.extend(summarize(name,now))
        decision_rows = decision(name,now,off,back)
        decisions.extend(decision_rows)
        if create:
            print(name,[v["accepted"] for v in decision_rows],flush=True)
    table("decisions.csv",decisions,create)
    table("replay.csv",replays,create)
    v = {(r["track"],r["method"]):r["accepted"] for r in decisions}
    usable = all(r["eligible"] for r in direct.exposure.values())
    controls = ("different","independent","single","psk","alternating","slope")
    info = dict(coverage=usable,repeatability=all(r["qualified"] for r in span),
                native={k:v["primary",k] for k in METHODS},
                replay={k:v["full",k] for k in METHODS},
                sensitive={k:v["full",k]>=20 if usable else None for k in METHODS[:2]},
                gain=v["full","longitude"]-v["full","static"] if usable else None,
                controls={k:max(v[c,k] for c in controls)<=2 if usable else None for k in METHODS[:2]})
    json_table("conclusion.json",info,create)
    pin("results.json",OUTPUT,create)
    return info


if __name__=="__main__":
    rule()
    if "--lock" in sys.argv:
        pin("implementation.json",TEST,True)
    else:
        pin("implementation.json",TEST)
        print(compare(data(),True))
