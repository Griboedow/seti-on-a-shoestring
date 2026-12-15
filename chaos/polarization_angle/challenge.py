"""One-band intervention versus common instrumental rotation on the same measurements."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
import pandas as pd
from angle import WIDTHS, NAMES, series, fit, evaluate, nulls, measure
from intake import HERE, LOCK, PLAN, FIELD, N, pin, load, advance, save

CASES = [(k,a) for k in ("map","random") for a in (30,60,90)]+[
    (k,90) for k in ("alternate","counter","slip")]+[("gain",0),("common_fast",0)]
DESIGN = ["challenge.py","challenge.md","lock.json"]+[
    f"{s}_{f}.npz" for s in "ABC" for f in FIELD]


@lru_cache(maxsize=6)
def current(stage,field):
    return load(stage,field)


def schedule(kind,w,j):
    rng = np.random.default_rng([109375,w,j])
    start = int(rng.integers(w))
    cells = ((advance("C")+N)//8)//w+4
    if kind=="map":
        x = np.cos(rng.uniform(0,np.pi))
        signs = np.empty(cells,dtype=int)
        for k in range(cells):
            x = 1.-2.*x*x
            signs[k] = 1 if x>=0 else -1
    elif kind in ("alternate","counter"):
        signs = 2*((np.arange(cells)//(1 if kind=="alternate" else 2))%2)-1
    else:
        signs = rng.choice([-1,1],size=cells)
    ticks = {}
    for s in "ABC":
        offset = w//4 if s!="A" and kind=="slip" else 0
        pos = np.arange(N//8)+advance(s)//8-start-offset
        ticks[s] = signs[pos//w+2]
    return start,ticks


def inject(data,kind,deg,u):
    if kind=="gain":
        return np.where(u>0,data["gain"][1],data["gain"][0])
    if kind=="common_fast":
        return np.where(u>0,data["alternating"],series(data))
    return series(data,angle=u*np.deg2rad(deg))


def trial(job):
    kind,deg,w,j = job
    start,ticks = schedule(kind,w,j)
    x = {s:inject(current(s,"W3"),kind,deg,ticks[s]) for s in "ABC"}
    models = [fit(v) for v in x["A"]]
    all_r = {}
    for s in "ABC":
        all_r[s],_ = evaluate(x[s],current(s,"W3"),current(s,"HIP9480"),
                              models,advance(s)//8)
    pre = [all(all_r[s][k]["passed"] for s in "ABC") for k in range(2)]
    passed = pre.copy()
    if any(pre):
        for s in "BC":
            null = nulls(x[s],models,advance(s)//8,[1609,ord(s)])
            for k in range(2):
                count = sum(q["maximum"]>=all_r[s][k]["edge"] for q in null)
                passed[k] &= count<=1
    results = []
    for k,m in enumerate(models):
        d = abs((m["origin"]-start+w//2)%w-w//2)
        clock = bool(m["width"]==w and d<=w/8)
        n,errors = 0,0
        if clock and passed[k] and kind in ("map","random"):
            for s in "ABC":
                meta,v = measure(x[s][k],m,advance(s)//8)
                central = meta["origin"]+w//2+np.arange(len(v))*w
                y = ticks[s][central]
                signs = np.where(v>0,1,-1)
                if s=="A":
                    orient = 1 if np.sum(signs*y)>=0 else -1
                else:
                    n += len(y)
                    errors += int(np.sum(signs*orient!=y))
        results.append(dict(kind=kind,degree=deg,width=w*8,trial=j,receiver=NAMES[k],
                    start=start*8,selected=m["width"]*8,origin=m["origin"]*8,
                    preliminary=pre[k],passed=passed[k],clock=clock,acquired=clock and passed[k],
                    bits=n,errors=errors))
    return results


def jobs():
    return [(kind,a,w,j) for kind,a in CASES for w in WIDTHS for j in range(16)]


def summary(df):
    return df.groupby(["kind","degree","receiver"],as_index=False).agg(
        n=("trial","size"),preliminary=("preliminary","sum"),passed=("passed","sum"),
        acquired=("acquired","sum"),bits=("bits","sum"),errors=("errors","sum"))


def run():
    pin("plan.json",PLAN)
    pin("lock.json",LOCK)
    pin("challenge.json",DESIGN,True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        out = []
        for i,r in enumerate(pool.map(trial,jobs(),chunksize=4)):
            out.extend(r)
            if (i+1)%128==0:
                print(i+1,flush=True)
    t = pd.DataFrame(out)
    save("trials",t)
    a = summary(t)
    save("sensitivity",a)
    print(a.to_string(index=False))


if __name__=="__main__":
    run()
