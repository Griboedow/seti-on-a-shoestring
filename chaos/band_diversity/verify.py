"""Audit interleaved bands, paired pilot masks, sign decisions and range coverage."""
import sys
import numpy as np
import pandas as pd
import evaluate as e
import ranges
from inference import compare, masks


def table(name):
    return pd.read_csv(e.HERE/(name+".csv"))


def audit_ranges():
    ranges.pin("plan.json",ranges.PLAN)
    ranges.pin("code.json",e.CODE)
    old = pd.read_csv(e.AGE/"ranges.csv")
    v = table("ranges")
    assert len(v)==120 and v.bytes.sum()==1500000000
    assert set(v.member).isdisjoint(old.member)
    assert v.sha256.str.fullmatch("[0-9a-f]{64}").all()
    assert set(v.member)=={f"B1937GPs/B1937GPs_{day}_{band:.4f}.pb"
        for day in e.DATES for band in e.BANDS if band not in ranges.KNOWN}
    for _,q in v.groupby("member"):
        assert len(q)==10 and np.all(np.diff(q.start)==ranges.src.CHUNK)
    t = pd.concat([old,v]).sort_values("start")
    assert np.all((t.start+t.bytes).to_numpy()[:-1]<=t.start.to_numpy()[1:])


def coverage():
    events = table("events")
    previous = pd.read_csv(e.AGE/"layout.csv")
    pilot = pd.read_csv(e.AGE.parent/"parallel_reference"/"times.csv")
    first = pd.concat([pilot[["mjd","index","utc_s"]],previous[previous["index"]<=640][["mjd","index","utc_s"]]])
    rows = []
    for day,layout in table("layout").groupby("mjd"):
        times = first[first.mjd==day].sort_values("index").utc_s.to_numpy()
        assert len(times)==641 and np.all(np.diff(times)>0)
        np.testing.assert_allclose(times[:640],layout.utc,rtol=0,atol=1.e-7)
        near = np.diff(times)<.004001
        bad = near.copy()
        bad[1:] |= near[:-1]
        assert np.array_equal(bad,layout.excluded)
        assert np.array_equal(layout["index"],np.arange(640))
        for k in (4,12):
            for j,tr,va,shared in masks(layout,k):
                assert len(tr)==k and np.max(tr)<np.min(va) and not bad[tr].any()
                assert np.all(tr//32==j-1) and np.all(va//32==j)
                assert not bad[va].any()
                for i in va:
                    rows.append(dict(mjd=day,k=k,frame=j,index=int(i),common=i in shared))
    pd.testing.assert_frame_equal(pd.DataFrame(rows),events)
    assert not events.duplicated(["mjd","k","index"]).any()
    return events


def independent(events,z):
    with np.load(e.HERE/"example.npz") as v:
        train,test = v["train"].astype(complex),v["test"].astype(complex)
        day,j = int(v["mjd"]),int(v["frame"])
    keep = (events.mjd==day)&(events.frame==j)&(events.k==12)
    assert len(train)==12 and keep.sum()==len(test)
    for k in range(8):
        rows = train[:,:,k].transpose(1,0,2,3).reshape(3,-1,500)
        u = np.linalg.svd(rows[0],full_matrices=False)[0][:,0]
        h = np.stack([u.conj()@x for x in rows])
        h /= np.linalg.norm(h,axis=-1,keepdims=True)
        a = np.sum(test[:,:,k]*h.conj()[None,:,None,:],axis=-1)
        p = np.sum(a[:,:1].conj()*a[:,1:],axis=-1)
        np.testing.assert_allclose(p,z[keep,:,k],rtol=1.e-6,atol=2.e-7)
    flipped = test.copy()
    flipped[::2,1] *= -1
    v = np.concatenate([train,flipped])
    signed = e.coordinates(v,np.arange(12),np.arange(12,len(v)))
    signed[::2,0] *= -1
    np.testing.assert_allclose(signed,z[keep],rtol=1.e-6,atol=2.e-7)


def verify():
    audit_ranges()
    events = coverage()
    with np.load(e.HERE/"phase.npz") as file:
        z = file["z"]
    assert z.shape==(len(events),2,8) and np.isfinite(z).all()
    independent(events,z)
    a,b,c,d = compare(events,z.real)
    for k,t in zip(("budgets","decisions","signs","correlations"),(a,b,c,d)):
        pd.testing.assert_frame_equal(t,table(k),check_dtype=False,
                                      check_exact=False,rtol=2.e-6,atol=2.e-8)
    assert len(d)==4*28 and len(b)==4 and len(c)==10
    for day,g in c.groupby("mjd"):
        common = g[g.case!="separate"]
        assert common.agree.nunique()==1
        assert common[common.case!="sky"].hits.nunique()==1
        r = a[(a.mjd==day)&(a.k==12)&(a.subset=="all")&(a.bands=="eight")].iloc[0]
        assert common[common.case=="map"].hits.iloc[0]==r.positive
    if "--raw" in sys.argv:
        e.run()
    print("Eight bands, verified time masks, exposure-matched pilot comparisons and shared sign replays.")


if __name__=="__main__":
    verify()
