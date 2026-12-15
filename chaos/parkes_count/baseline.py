"""Audit linear transfer from the main pulse into the nominally displaced filter."""
import hashlib
import json
import sys

import numpy as np
import pandas as pd

from power import HERE, BLOCK
from fold import cached, amplitudes, SIDE
from timing import rho, words


def lock(create=False):
    rec = {p:hashlib.sha256((HERE/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in ["baseline.md","baseline.py","analysis_lock.json"]}
    path = HERE/"baseline_lock.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == rec


def projections(data):
    c = data["centers"]
    w = pd.read_csv(HERE/"template.csv").weight.to_numpy()
    idx = c[:,None]+SIDE
    off_rows = np.concatenate([(idx+d)//BLOCK for d in (-768,768)],axis=1)
    raw_baseline = data["offsum"].astype(float).sum(axis=1)/(2*len(w))
    # Row projection induced by a unit-norm main template in each rotation.
    row_sums = np.zeros(len(data["mean"]))
    np.add.at(row_sums,(idx//BLOCK).ravel(),np.tile(w,len(c))/BLOCK)
    full = amplitudes(data)
    detail = {}
    for j,key in enumerate(["on","control"]):
        rows = (idx+j*500)//BLOCK
        x = data[key].sum(axis=2,dtype=float)
        orig = full[j].sum(axis=1)
        plain = (x-raw_baseline[:,None])@w
        diff = orig-plain
        m = data["mean"].sum(axis=1)
        val = (m[off_rows].mean(axis=1)[:,None]-m[rows])@w
        np.testing.assert_allclose(val,diff,rtol=1.e-9,atol=1.e-9)
        weight = np.broadcast_to(w,x.shape).copy()
        same = rows==rows[:,:1]
        for mask in [same,~same]:
            sub = (mask*w).sum(axis=1)/np.maximum(mask.sum(axis=1),1)
            weight -= mask*sub[:,None]
        weight /= np.linalg.norm(weight,axis=1,keepdims=True)
        local = (x*weight).sum(axis=1)
        offsets = np.random.default_rng(864).normal(0,200,len(m))
        np.testing.assert_allclose(local,((x+offsets[rows])*weight).sum(axis=1),atol=2.e-9,rtol=1.e-9)
        detail[key] = dict(initial=orig,uncentered=plain,row_term=diff,local=local)
    transfer = (row_sums[off_rows].mean(axis=1)[:,None]-row_sums[(idx+500)//BLOCK])@w
    return detail,transfer


def rate(y,x):
    return float((y-y.mean())@(x-x.mean())/((x-x.mean())@(x-x.mean())))


def diagnostic(data,create=False,raw=False):
    lock()
    table,unit = projections(data)
    f = HERE/"baseline.json"
    if create or raw:
        pairs = words.source()[0].reshape(-1,2)
        q = pd.read_csv(HERE/"offset.csv")
        start = int(q.loc[q.chosen,"start"].iloc[0])
        rows = []
        for j,sec in [(1,"B"),(2,"C")]:
            i = j*1300
            for col,site in enumerate(["parkes","fast"]):
                x = pairs[i:i+1300,col]
                for label,t in table.items():
                    slopes = {}
                    for kind,v in t.items():
                        y = v[start+i:start+i+1300]
                        slopes[kind] = rate(y,x)
                        rows.append(dict(section=sec,site=site,window=label,method=kind,
                                         rho=round(rho(y,x),10),slope=round(slopes[kind],10)))
                    assert abs(slopes["initial"]-slopes["uncentered"]-slopes["row_term"])<1.e-8
        if create and not f.exists():
            f.write_bytes((json.dumps(rows,indent=2)+"\n").encode())
        rec = pd.DataFrame(json.loads(f.read_text()))
        pd.testing.assert_frame_equal(pd.DataFrame(rows),rec,check_exact=False,rtol=1.e-8,atol=1.e-8)
    df = pd.DataFrame(json.loads(f.read_text()))
    a = pd.read_csv(HERE/"agreement.csv")
    for (sec,site,window),q in df.groupby(["section","site","window"]):
        z = q.set_index("method")
        v = a[(a.section==sec)&(a.source==site)].iloc[0]
        np.testing.assert_allclose(z.rho.initial,v.full if window=="on" else v.control,atol=1.e-8)
        assert abs(z.slope.initial-z.slope.uncentered-z.slope.row_term)<1.e-7
    summary = dict(minimum=float(unit.min()),median=float(np.median(unit)),maximum=float(unit.max()),
                   zero=int((abs(unit)<1.e-9).sum()),n=int(len(unit)))
    g = HERE/"coupling.json"
    if create and not g.exists():
        g.write_bytes((json.dumps(summary,indent=2)+"\n").encode())
    ref = json.loads(g.read_text())
    for k,v in summary.items():
        np.testing.assert_allclose(v,ref[k],atol=1.e-9)
    return df,summary


if __name__=="__main__":
    if "--lock" in sys.argv:
        lock(True)
    else:
        df,summary = diagnostic(cached(),True)
        print(df.query("site=='fast'").to_string(index=False))
        print(summary)
