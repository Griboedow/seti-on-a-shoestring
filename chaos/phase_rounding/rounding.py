"""Select phase precision once and check numerical invariance on both observing dates."""
from pathlib import Path
import sys
import json

import numpy as np
import pandas as pd

from limits import BITS, METHODS, compare, summarize

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"hand_reference"))
import responses
sys.path.pop(0)
DATES = responses.DATES


def pin(name,files,create=False):
    import hashlib
    rec = {}
    for item in files:
        b = (HERE/item).read_bytes()
        if not item.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        rec[item] = hashlib.sha256(b).hexdigest()
    f = HERE/(name+".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==rec


def plan(create=False):
    responses.plan()
    pin("plan",["protocol.md","limits.py","compute.py","exhaustive.cl","rounding.py",
                "../hand_reference/model_lock.json"],create)


def lock(section,create=False):
    names = ["plan.json","development.csv","selection.json"] if section=="development" else [
        "choice_lock.json","confirmation.csv","decision.csv"]
    names.extend(["../hand_reference/"+section+s for s in [".npz","_layout.csv"]])
    pin("choice_lock" if section=="development" else "confirmation_lock",names,create)


def save(name,df,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=1.e-10)
    return df


def choose(dev,create=False):
    selected = {}
    for method in METHODS:
        a = dev[(dev.method==method)&(dev.window=="near")].groupby("bits").fraction.min()
        eligible = a[a>=.95]
        selected[method] = int(eligible.index.min()) if len(eligible) else None
    f = HERE/"selection.json"
    if create and not f.exists():
        f.write_bytes((json.dumps(selected,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==selected
    return selected


def scan(section,create=False,device=None):
    plan()
    if section=="confirmation":
        lock("development")
    events,x = responses.pack(section)
    out = []
    for day,frame in events.groupby("mjd",sort=False):
        for r,window in enumerate(("near","blank"),start=1):
            p,t = x[frame.index,0,0],x[frame.index,0,r]
            for b in BITS:
                z = compare(p,t,b,device)
                for j,method in enumerate(METHODS):
                    stats = summarize(z[:,j,:])
                    out.append(dict(mjd=day,window=window,method=method,bits=b,**stats))
    df = save(section,pd.DataFrame(out),create)
    if section=="development":
        choice = choose(df,create)
    else:
        choice = choose(pd.read_csv(HERE/"development.csv"))
        rows = []
        for method,b in choice.items():
            for day in DATES:
                sel = df[(df.method==method)&(df.mjd==day)&(df.bits==b)]
                near = sel[sel.window=="near"]
                ratio = np.nan if b is None else float(near.fraction.iloc[0])
                rows.append(dict(method=method,mjd=day,bits=b,certified=ratio,passed=ratio>=.95))
        save("decision",pd.DataFrame(rows),create)
    lock(section,create)
    return df,choice


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    gpu = None
    if "--gpu" in sys.argv:
        from compute import Exhaustive
        gpu = Exhaustive()
    for part in responses.SECTIONS:
        if "--"+part in sys.argv:
            df,picks = scan(part,"--create" in sys.argv,gpu)
            print(picks,flush=True)
            print(df[df.window=="near"].pivot(index="bits",columns=["method","mjd"],
                                               values="fraction").round(4).to_string())
    if gpu is not None:
        print("GPU dot products verified against convex hulls",gpu.count)
