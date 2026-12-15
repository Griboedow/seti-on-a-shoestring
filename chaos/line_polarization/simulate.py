"""Source and instrument replays using earlier, separate W3 and HIP9480 voltages."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
sys.path.insert(0,str(Path(__file__).resolve().parent))
from survey import HERE, LINES, capture, save, pin, PLAN, FROZEN
from receiver import channels, train, test, halves, WIDTHS, N, origin

CASES = [(k,a) for k in ("map","random") for a in (15,30,60,90)]+[
    (k,90) for k in ("receiver","offset","alternate","counter","sine","smooth")]+[("gain",0)]
DESIGN = ["challenge.md","simulate.py","lock.json"]+[
    f"../drifting_echo/{s}_{f}.npz" for s in "ABC" for f in ("W3","HIP9480")]


@lru_cache(maxsize=6)
def data(s,f):
    return {k:z.astype(complex) for k,z in capture.load(s,f).items() if k in LINES}


def advance(s):
    return (capture.FIRST[s]-capture.FIRST["A"])*516608//1024


def sequence(kind,w,trial):
    rng = np.random.default_rng([98288,trial,w])
    start = int(rng.integers(w))
    cells = (advance("C")+N)//w+4
    if kind == "map":
        x = np.cos(rng.uniform(0,np.pi))
        signs = []
        for j in range(cells):
            x = 1.-2.*x*x
            signs.append(1 if x >= 0 else -1)
        values = np.array(signs)
    elif kind in ("alternate","counter"):
        values = 2*((np.arange(cells)//(1 if kind=="alternate" else 2))%2)-1
    else:
        values = rng.choice([-1,1],size=cells)
    ticks = {}
    for s in "ABC":
        offset = w//4 if (s!="A" and kind=="offset") else 0
        pos = np.arange(N)+advance(s)-start-offset
        u = values[pos//w+2]
        if kind=="sine":
            u = np.sin(np.pi*pos/(2*w))
        if kind=="smooth":
            u = gaussian_filter1d(rng.normal(size=N),.5*w)
            u /= np.sqrt(np.mean(u*u))
        ticks[s] = u
    return start,ticks


def inject(z,kind,deg,values):
    if kind=="none":
        return z
    out = {k:v.copy() for k,v in z.items()}
    mult = 1+.3*values if kind=="gain" else np.exp(1j*np.deg2rad(deg)*values)
    for k in LINES:
        out[k][:3 if kind=="receiver" else 1,1] *= mult
    return out


def decisions(x,m,advance_by,labels):
    pp = channels(x,0)[1]
    w,o = m["w"],origin(m,advance_by)
    u = [halves(v,w,o).mean(axis=1)@a-b for v,a,b in zip(pp,m["axes"],m["offsets"])]
    chosen = np.where(u[0]+u[1]>0,1,-1)
    actual = labels[o+w//2+np.arange(len(chosen))*w]
    return chosen,actual


def trial(spec):
    kind,deg,w,j = spec
    start,ticks = sequence(kind,w,j)
    x = {s:inject(data(s,"W3"),kind,deg,ticks[s]) for s in "ABC"}
    off = {s:inject(data(s,"HIP9480"),kind,deg,ticks[s]) if kind=="receiver"
           else data(s,"HIP9480") for s in "ABC"}
    m = train(channels(x["A"],0)[1])
    d = abs((start-m["origin"]+w//2)%w-w//2)
    clock = (m["w"]==w and d<=w//8 and kind not in ("none","sine","smooth"))
    results = {}
    for s in "ABC":
        results[s],_ = test(x[s],off[s],m,advance(s),None)
    ok = all(r["passed"] for r in results.values())
    if ok:
        for s in "BC":
            results[s],_ = test(x[s],off[s],m,advance(s),[160512,ord(s)])
        ok = all(r["passed"] for r in results.values())
    n,errors = 0,0
    if ok and clock and kind in ("map","random"):
        choices,truth = decisions(x["A"],m,0,ticks["A"])
        orientation = 1 if np.sum(choices*truth)>=0 else -1
        for s in "BC":
            choices,truth = decisions(x[s],m,advance(s),ticks[s])
            errors += int(np.sum(choices*orientation!=truth))
            n += len(truth)
    return dict(kind=kind,degree=deg,width=w,trial=j,start=start,fitted=m["w"],
                origin=m["origin"],edge=min(r["edge"] for r in results.values()),
                rho=min(r["rho"] for r in results.values()),passed=ok,clock=clock,
                acquired=ok and clock,bits=n,errors=errors)


def jobs():
    return [(kind,a,w,i) for kind,a in CASES for w in WIDTHS for i in range(16)]+[("none",0,8,0)]


def summary(df):
    return df.groupby(["kind","degree"],as_index=False).agg(
        n=("trial","size"),passed=("passed","sum"),acquired=("acquired","sum"),
        bits=("bits","sum"),errors=("errors","sum"))


def run():
    pin("plan.json",PLAN)
    pin("lock.json",FROZEN)
    pin("challenge.json",DESIGN,True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        out = []
        for i,r in enumerate(pool.map(trial,jobs(),chunksize=4)):
            out.append(r)
            if (i+1)%128==0:
                print(i+1,flush=True)
    t = pd.DataFrame(out)
    save("trials",t)
    a = summary(t)
    save("sensitivity",a)
    print(a.to_string(index=False))


if __name__ == "__main__":
    run()
