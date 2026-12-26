"""Audit all eligible pairs and simulate conservative detection / limit replacement."""
import csv
from datetime import datetime
import math

import numpy as np

from limit import get,extract,store


def verify(rows, summary):
    data = [r for r in rows if r["name"]==summary["name"]]
    if not data:
        return
    flux=float(summary["mJy"])
    pairs=[(a,b) for i,a in enumerate(data) for b in data[i+1:]
           if abs((a["date"]-b["date"]).days)>=7 and abs((a["date"]-b["date"]).total_seconds())>=604800]
    assert bool(pairs)==bool(summary["flat"])
    for slope,key in [(0,"flat"),(-.7,"fall"),(2,"rise")]:
        def upper(r):
            return r["upper"]/(.8*flux*(r["MHz"]/3000)**slope)
        expected=min(max(upper(a),upper(b)) for a,b in pairs)
        assert math.isclose(expected,float(summary[key]),rel_tol=1e-6)
    def minimum(r):
        return math.log(r["upper"]/(.8*.5*flux))/math.log(r["MHz"]/3000)
    expected=max(min(minimum(a),minimum(b)) for a,b in pairs)
    assert math.isclose(expected,float(summary["min_index"]),rel_tol=1e-6)
    direct=[(a,b) for a,b in pairs if a["kind"].endswith("detection") and b["kind"].endswith("detection")]
    return any(max(a["upper"],b["upper"])<flux*.4 for a,b in direct)


def sensitivity(rows, summary,rng):
    data = [r for r in rows if r["name"]==summary["name"]]
    s = np.array([r["sI"] for r in data])
    t = np.array([(r["date"]-datetime(2000,1,1)).total_seconds() for r in data])
    flux=float(summary["mJy"])
    rec=dict(name=summary["name"],trials=100000)
    n = rng.standard_normal((rec["trials"],len(data))) * s
    for level in (0,10,25,50):
        # Equivalent to observed + 5 s if detected, 10 s if observed <= 5 s.
        x = n + flux*.8*level/100
        below = np.maximum(10*s,x+5*s)<flux*.4
        t0=np.min(np.where(below,t,np.inf),axis=1)
        t1=np.max(np.where(below,t,-np.inf),axis=1)
        rec[f"n{level}"]=int(np.sum(t1-t0>=604800))
    return rec


def later(rows, summaries):
    check = [r for r in summaries if r["flat"] and float(r["flat"])<.5]
    ids = {r["id"]:r["name"] for r in rows if r["name"] in {s["name"] for s in check}}
    offsets = []
    with get("radio.dat").open() as f:
        for index,line in enumerate(f,1):
            if line[:10] not in ids or line[552:571].strip()!="VLA":
                continue
            freq=float(line[346:353])
            if not 2900<=freq<=3100:
                continue
            name=ids[line[:10]]
            peak=float(line[354:362])
            baseline=next(.5*float(s["mJy"]) for s in check if s["name"]==name)
            rec=dict(name=name,row=index,MHz=freq,start=line[256:279].strip(),
                     flag=line[456:472].strip(),source=line[586:605].strip(),
                     half=baseline,peak=peak,err=line[363:373].strip(),total=line[374:383].strip(),
                     total_err=line[384:393].strip())
            if rec["start"]>"2020":
                rec["scaled"]=peak/.92
            offsets.append(rec)
    return offsets


def run():
    with open("limits.csv") as f:
        summaries=list(csv.DictReader(f))
    with open("../cold/stars.csv") as f:
        data=extract(list(csv.DictReader(f)))
    rng = np.random.default_rng(413811)
    table=[]
    for s in summaries:
        if s["control"]=="0" and s["flat"]:
            direct=verify(data,s)
            row=sensitivity(data,s,rng)
            row["direct"]=direct
            table.append(row)
    store("sensitivity",table)
    store("vla",later(data,summaries))
    print("Direct:",[r["name"] for r in table if r["direct"]])
    for key in ["n0","n10","n25","n50"]:
        print(key,sum(r[key] for r in table),[r["name"] for r in table if r[key]>95000])


if __name__=="__main__":
    run()
