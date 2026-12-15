"""Verify clock disambiguation, raw interval separation and all test decisions."""
from pathlib import Path
import re
import sys
import json
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent))
import benchmark
import selection
import observations as obs
from resolve import HERE, base, resolve, pin, INPUT


def compare(name,df):
    pd.testing.assert_frame_equal(df,pd.read_csv(HERE/(name+".csv")),check_exact=False,
                                  check_dtype=False,rtol=2.e-6,atol=1.e-10)


def ranges(full):
    spans = {138370:[],138404:[]}
    total = 0
    for scan in obs.SCANS:
        for stage in obs.STRETCHES:
            rec = pd.read_csv(HERE/f"{scan}_{stage}_ranges.csv")
            assert len(rec)==32
            for job,r in zip(obs.jobs(scan,stage),rec.to_dict("records"),strict=True):
                assert all(r[k]==v for k,v in job.items())
                assert re.fullmatch("[0-9a-f]{64}",r["sha256"])
                assert r["packet"]==(-1 if r["channel"]==7 else 16384*r["block"])
                assert 0<=r["first"]<r["last"]<obs.v.SIZE
                spans[r["file_id"]].append((r["first"],r["last"]))
                total += r["last"]-r["first"]+1
                if full:
                    assert obs.echo.download(job,True)==r
            y = obs.load(scan,stage)
            assert all(x.shape==(3,2,8192) and np.isfinite(x).all() for x in y.values())
            if full:
                original = obs.reduce(scan,stage)
                for k,v in y.items():
                    np.testing.assert_allclose(v,original[k],rtol=1e-6,atol=2e-5)
        for t in pd.read_csv(obs.v.HERE/f"{scan}_ranges.csv").itertuples():
            if t.file_id in spans:
                spans[t.file_id].append((t.start,t.end))
    assert total==96*(6656+524288*4)
    for k in ("fit","near","far"):
        for t in pd.read_csv(obs.echo.HERE/f"{k}_ranges.csv").itertuples():
            if t.file_id in spans:
                spans[t.file_id].append((t.first,t.last))
    for iv in spans.values():
        iv.sort()
        assert all(a[1]<b[0] for a,b in zip(iv,iv[1:]))


def sky():
    pin("design.json",INPUT)
    pin("plan.json",obs.PLAN)
    pin("lock.json",obs.LOCK)
    expected = json.loads((HERE/"forecast.json").read_text())
    for scan in obs.SCANS:
        fit = resolve(obs.load(scan,"fit"))
        obs.check_models(fit,expected[scan])
        w = fit["chosen"]["w"]
        assert abs(fit["initial"]["origin"]-fit["alternative"]["origin"])==w//2
        assert fit["changed"]==(fit["rho_alternative"]>fit["rho_initial"])
    rows,null = obs.evaluate()
    compare("measurements",rows)
    compare("shifts",null)
    assert len(rows)==6 and len(null)==796
    assert not null.duplicated(["scan","stretch","shift"]).any()
    assert np.array_equal(rows.control,abs(rows[[f"guard{i}" for i in range(1,5)]]).max(axis=1))
    assert not rows[rows.stretch!="fit"].strict.any()
    assert rows.strict.tolist()==[False,False,False,True,False,False]
    assert rows.exceed.tolist()==[0,96,83,0,132,12]


def selection_check(full):
    a = pd.read_csv(HERE/"reacquired.csv")
    assert list(zip(a.scan,a["shift"])) == selection.jobs()
    assert a.groupby("scan").width.value_counts().tolist()==[389,10,383,16]
    for scan,count in zip(obs.SCANS,(37,31)):
        ref = selection.one((scan,0))
        assert ((a.scan==scan)&(a.initial>=ref["initial"])).sum()==count
    if full:
        selection.run()
    else:
        k = list(range(0,len(a),79))
        d = pd.DataFrame([selection.one(selection.jobs()[j]) for j in k])
        pd.testing.assert_frame_equal(a.iloc[k].reset_index(drop=True),d,
                                      check_dtype=False,check_exact=False,rtol=2e-6,atol=1e-10)


def sensitivity(full):
    t = pd.read_csv(HERE/"trials.csv")
    assert len(t)==961
    assert list(t[["kind","degree","width","trial"]].itertuples(index=False,name=None))==benchmark.jobs()
    assert np.array_equal(t.changed,t.rho_other>t.rho_before)
    assert np.array_equal(abs(t.origin-t.old_origin),np.where(t.changed,t.fitted//2,0))
    assert np.array_equal(t.strict,t.passed & (t.q<.2) & (t.timer<.35))
    assert np.array_equal(t.final_lock,t.strict & t.new_lock)
    for origin,passed,what in (("origin","passed","new_lock"),("old_origin","old_passed","old_lock")):
        d = abs((t[origin]-t.start+t.width/2)%t.width-t.width/2)
        ok = (t.width==t.fitted) & (d<=t.width/8) & ~t.kind.isin(["none","sine","smooth"])
        assert np.array_equal(t[what],ok & t[passed])
    a = benchmark.summary(t)
    compare("sensitivity",a)
    m = a[(a.degree==90) & a.kind.isin(["map","random"])]
    assert m.old_lock.tolist()==[26,25] and m.new_lock.tolist()==[64,64]
    assert m.final_lock.tolist()==[59,61] and m.errors.tolist()==[996,971]
    assert a[a.kind.isin(["gain","counter","alternate","sine","smooth"])].strict.sum()==0
    for key in ("old_passed","passed","strict"):
        assert np.array_equal(t[(t.kind=="random") & (t.degree==90)][key],t[t.kind=="receiver"][key])
    if full:
        benchmark.run()
    else:
        ii = list(range(0,len(t),63))+[960]
        repeat = pd.DataFrame([benchmark.replay(benchmark.jobs()[i]) for i in ii])
        pd.testing.assert_frame_equal(t.iloc[ii].reset_index(drop=True),repeat,
                                      check_exact=False,check_dtype=False,rtol=2e-6,atol=1e-10)


if __name__=="__main__":
    ranges("--raw" in sys.argv)
    sky()
    selection_check("--all-trials" in sys.argv)
    sensitivity("--all-trials" in sys.argv)
    print("Both 2017 acquisitions, 192 fresh ranges, 796 shifts and 961 paired trials verified.")
