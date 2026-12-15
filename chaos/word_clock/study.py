"""A prior Kepler replay and a separate TESS validation with a frozen tick width."""
import sys

import numpy as np
import pandas as pd

from fast import HERE, binning, choice, packet, plan, save, scores, selection
from model import analyze, train

sys.path.insert(0,str(HERE.parent/"mv_gate"))
import window as previous
sys.path.pop(0)


def injections(sections,fit,offset):
    trials = []
    for mode,c in previous.SCHEDULES:
        for i in range(24):
            trial = i+offset
            streams = {s:previous.inject(x,mode,c,trial,j)[0]
                       for j,(s,x) in enumerate(sections.items())}
            data = analyze(streams,fit,[71821,trial])
            for method in ("angular","rank"):
                r = [a for a in data if a["method"]==method]
                scheduled = i%6 if mode in ["alt","constant"] and c>0 else -1
                right = r[0]["anchor"]==scheduled
                ok = [z["passed"] for z in r]
                trials.append(dict(pattern=mode,contrast=c,trial=i,scheduled=scheduled,
                                   method=method,anchor=r[0]["anchor"],right=right,
                                   min_chunks=min(z["chunks"] for z in r),acquired=right and all(ok[:2]),
                                   transfer=right and all(ok[2:]),blind=all(ok),exact=right and all(ok),
                                   **{z["month"]+"_"+z["flux"]+"_"+field:z[field]
                                      for z in r for field in ("peak","rank","margin")}))
    return pd.DataFrame(trials)


def kepler(create=False):
    plan()
    sections = previous.load()
    rows = []
    with np.load(HERE.parent/"reference_prediction"/"A.npz") as f:
        for k in previous.KICS:
            fit = [train(f[f"{k}_{name}"].astype(float)) for name in ("sap","pdc")]
            parts = {s:sections[k,s] for s in "ABC"}
            if k==previous.MV:
                x = {s:y[:,(-t)%12:] for s,(t,y) in parts.items()}
                dev = save("development",injections(x,fit,0),create)
            real = {s:y[:,(-t)%6:] for s,(t,y) in parts.items()}
            rows.extend(dict(kic=k,**r) for r in analyze(real,fit,[63242,k]))
    return dev,save("kepler",pd.DataFrame(rows),create)


def early(create=False,raw=False,fetch=False):
    plan()
    first = packet("early",create,raw,fetch)
    w = selection(first,create)
    choice(create)
    return w,first


def later(create=False,raw=False,fetch=False):
    w,first = early(False,raw,fetch)
    visits = packet("later",create,raw,fetch)
    save("confirmation",scores(visits,[w]),create)
    fit = [train(x) for x in binning(first[40],w)]
    x = {s:binning(visits[k],w) for k,s in zip(visits,"ABC",strict=True)}
    trials = save("validation",injections(x,fit,600),create)
    sky = {s:y[:,:2*(y.shape[1]//2)].reshape(2,-1,2).mean(axis=-1) for s,y in x.items()}
    return trials,save("tess",pd.DataFrame(analyze(sky,fit,[2112,53])),create)


def report(data):
    trials,obs = data
    print(trials.groupby(["method","pattern","contrast"])[
        ["right","acquired","transfer","blind","exact"]].sum().to_string())
    print(obs[obs.flux=="sap"].iloc[:,:12].to_string(index=False))


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    if "--kepler" in sys.argv:
        report(kepler(True))
    if "--early" in sys.argv:
        print("Selected width",early(True,fetch=True)[0])
    if "--later" in sys.argv:
        report(later(True,fetch=True))
