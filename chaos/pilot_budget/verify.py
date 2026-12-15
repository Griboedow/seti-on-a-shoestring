"""Audit masks and decisions for all schedules. Refit all templates with --cache."""
import sys
import json
import numpy as np
import pandas as pd
import replay as r


def table(name):
    return pd.read_csv(r.HERE/(name+".csv"))


def audit(part):
    _,first,count = r.PARTS[part]
    x = table(part)
    p = table(part+"_prompts")
    assert len(x)==2*len(r.BUDGET)*len(r.POLICY)*(count//32-1)
    assert not x.duplicated(["mjd","k","policy","frame"]).any()
    assert x["k"].isin(r.BUDGET).all() and x.policy.isin(r.POLICY).all()
    parent = pd.read_csv(r.PARTS[part][0]/"layout.csv")
    assert len(p)==len(parent) and np.array_equal(p.ok,~parent.excluded)
    assert np.array_equal(p.mjd,parent.mjd)
    np.testing.assert_allclose(p.utc,parent["utc_s" if part=="initial" else "utc"],rtol=0,atol=2.e-8)
    for (day,k,policy),v in x.groupby(["mjd","k","policy"]):
        z = p[p.mjd==day]
        t = z.utc.to_numpy()
        power = z.brightness.to_numpy()
        ok = z.ok.to_numpy()
        for row,expected in zip(v.to_dict("records"),r.roles(power,ok,k,policy),strict=True):
            j,tr,idx,pilot = expected
            assert row["frame"]==j
            assert row["train"]==r.packed(tr,(j-1)*32)
            assert row["test"]==r.packed(idx,j*32)
            assert row["reserved"]==r.packed(idx[pilot],j*32)
            assert row["train"].bit_count()==row["reserved"].bit_count()==k
            assert row["positive"] & ~row["test"]==row["blank"] & ~row["test"]==0
            use = row["test"] & ~row["reserved"]
            assert use.bit_count()==row["used"] and row["used"]==row["n"]-k
            assert row["n"]==len(idx)
            assert (use & row["positive"]).bit_count()==row["hits"]
            assert (use & row["blank"]).bit_count()==row["empty"]
            assert row["positive"].bit_count()==row["all_hits"]
            assert abs(float((t[idx]-t[tr[-1]]).mean())-row["age"])<1.e-7
    s = r.summary(x)
    pd.testing.assert_frame_equal(s,table(part+"_summary"),check_exact=False,check_dtype=False)
    return s


def verify():
    r.pin("plan.json",r.INPUT)
    r.pin("lock.json",r.LOCK)
    a = audit("initial")
    b = audit("later")
    chosen = r.choose(a)
    assert chosen==json.loads((r.HERE/"choice.json").read_text())=={"k":12,"qualified":True}
    q = b[b.policy=="regular"].set_index(["k","mjd"])
    assert b[(b.k==12)&(b.policy=="regular")].passed.all()
    for d in r.DATES:
        assert q.loc[(12,d),"net"]>q.loc[(24,d),"net"]
        bright, = b[(b.mjd==d)&(b.k==12)&(b.policy=="bright")].to_dict("records")
        assert bright["all_acc"]>q.loc[(12,d),"all_acc"]+.03
        assert bright["acc"]<q.loc[(12,d),"acc"]+.03
    assert q.loc[12].used.sum()==734 and q.loc[12].hits.sum()==497
    assert q.loc[24].used.sum()==278 and q.loc[24].hits.sum()==209
    if "--cache" in sys.argv:
        for part in r.PARTS:
            r.run(part)
    print("B1937+21 pilot masks, frame decisions, budget selection and later comparisons verified.")


if __name__=="__main__":
    verify()
