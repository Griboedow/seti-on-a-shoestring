"""Measured phases and ordinary counterexamples to a common label interpretation."""
import sys
import numpy as np
import pandas as pd
from screen import HERE, N, TARGETS, MODES, angles, save, inputs, measure, control, choose, pin, plan

FILES = ["plan.json","detail.csv","visits.csv","observed.csv","placements.csv","summary.csv"]


def cases(x,m,key):
    n = len(x)
    rng = np.random.default_rng(key)
    u = angles.fractions(rng.integers(2,size=(N,1,n+51)))
    k = rng.integers(m,size=(N,2,n))
    axis = rng.uniform(-np.pi,np.pi,size=(N,2,1))
    noise = np.deg2rad(rng.normal(size=(N,2,n)))
    err = np.angle(x*x.sum(axis=0).conj()).T
    t = angles.TAU/m
    shared = axis+t*(k[:,:1]+u)
    yield shared+noise
    yield shared+.25*err
    yield shared+err
    yield axis+t*u+noise
    yield axis+t*(k+u)+noise
    yield axis+t*(k[:,:1]+rng.random((N,1,n)))+noise
    pos = rng.integers(31,size=(N,1,1))
    index = (np.arange(n+51)+pos)%31
    phase = angles.fractions(angles.WORD[index])
    counter = (np.arange(n)+rng.integers(m,size=(N,1,1)))%m
    yield axis+t*(counter+phase)+noise


def trials(target,m,blank):
    group = inputs(target)["sky"]
    gen = [cases(x,m,[40219,TARGETS.index(target),m,j]) for j,(_,x) in enumerate(group)]
    for label,series in zip(MODES,zip(*gen,strict=True),strict=True):
        picked = None
        ok = np.ones(N,bool)
        angular = np.ones(N,bool)
        for y in series:
            result = measure(y)
            if picked is None:
                picked = choose(result["early"])
                idx = (np.arange(N),np.maximum(0,picked-2))
                ok &= picked!=0
                angular &= picked!=0
            ok &= result["both"][idx]
            angular &= result["angular"][idx]
        # Only a complete forward pass can be vetoed by the time reversal.
        reverse = ok.copy()
        for y in series:
            keep = np.flatnonzero(reverse)
            if not len(keep):
                break
            rr = measure(y[keep,:,::-1])
            reverse[keep] &= rr["both"][np.arange(len(keep)),picked[keep]-2]
        accepted = ok&~reverse&~blank[idx[1]]
        for j in range(N):
            yield dict(target=target,m=m,mode=label,trial=j,chosen=picked[j],
                       angular=angular[j],labels=ok[j],veto=ok[j] and not accepted[j],
                       accepted=accepted[j],exact=accepted[j] and picked[j]==m)


def summarize(df):
    return df.groupby(["target","m","mode"],sort=False)[
        ["angular","labels","veto","accepted","exact"]].sum().reset_index()


def run(create=False,full=False):
    plan()
    details,visits,obs,tests = [],[],[],[]
    for target in TARGETS:
        t,v,k,flags = control(target)
        details.extend(t)
        visits.extend(v)
        obs.append(k)
        print(k,flush=True)
        if create or full:
            for m in (2,4,8):
                tests.extend(trials(target,m,flags))
    save("detail",details,create)
    save("visits",visits,create)
    save("observed",obs,create)
    if create or full:
        save("placements",tests,create)
    table = summarize(pd.read_csv(HERE/"placements.csv"))
    save("summary",table,create)
    pin("signals_lock",FILES,create)
    print(table.pivot(index=["target","m"],columns="mode",values="exact").to_string())


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    else:
        run("--create" in sys.argv,"--all" in sys.argv)
