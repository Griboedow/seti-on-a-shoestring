"""Audit event roles, bins and independent projections from a compact raw example."""
import sys
import numpy as np
import pandas as pd
from cache import HERE, OLD, FIRST, COUNT, CHUNKS, DATES, FREQS, src
import filters as f
import replay
from measure import report
from agreement import check, distribution


def table(name):
    return pd.read_csv(HERE/(name+".csv"))


def compare(name,d):
    pd.testing.assert_frame_equal(d,table(name),check_dtype=False,
                                  check_exact=False,rtol=2.e-6,atol=2.e-8)


def ranges():
    t = table("ranges")
    before = pd.read_csv(OLD/"ranges.csv")
    assert len(t)==1+4*CHUNKS and t.start.nunique()==len(t)
    old = t[t.start.isin(before.start)]
    pd.testing.assert_frame_equal(before,old.reset_index(drop=True))
    assert t.sha256.str.fullmatch("[0-9a-f]{64}").all()
    assert t.bytes.sum()-old.bytes.sum()==4*(CHUNKS-4)*src.CHUNK
    a = t.sort_values("start")
    assert np.all((a.start+a.bytes).to_numpy()[:-1]<=a.start.to_numpy()[1:])
    for name,q in t.iloc[1:].groupby("member"):
        assert len(q)==CHUNKS and (np.diff(q.start)==src.CHUNK).all()
        assert name in [f"B1937GPs/B1937GPs_{day}_{freq:.4f}.pb" for day in DATES for freq in FREQS]


def plan():
    t = table("layout")
    e = table("events")
    w = table("sections")
    assert len(t)==len(DATES)*COUNT and set(t.mjd)==set(DATES)
    assert not e.duplicated(["mjd","index"]).any()
    assert not w.duplicated(["mjd","group","section"]).any()
    assert set(zip(w.mjd,w.group,w.section))==set(zip(e.mjd,e.group,e.section))
    for day in DATES:
        a = t[t.mjd==day]
        assert a["index"].tolist()==list(range(FIRST,FIRST+COUNT))
        utc = a.utc_s.to_numpy()
        assert (np.diff(utc)>0).all()
        near = np.diff(utc)<.004001
        assert np.array_equal(a.excluded.to_numpy()[1:-1],near[1:]|near[:-1])
        assert np.array_equal(a.train,(a["index"]-FIRST)%32<24)
        assert np.array_equal(a.group,(a["index"]-FIRST)//192)
        assert np.array_equal(a.section,(a["index"]-FIRST)%192//32)
        anchors = {}
        for g,k,tr,va in replay.sections(a):
            if k and g not in anchors:
                continue
            if k==0:
                anchors[g] = tr
            q = e[(e.mjd==day)&(e.group==g)&(e.section==k)]
            r, = w[(w.mjd==day)&(w.group==g)&(w.section==k)].to_dict("records")
            assert tr.max()<va.min() and set(tr).isdisjoint(va)
            assert q["index"].tolist()==va.tolist()
            assert r["n_train"]==len(tr) and r["n_test"]==len(va)
            np.testing.assert_allclose(q.utc_s,utc[va-FIRST],atol=2.e-8,rtol=0)
            np.testing.assert_allclose(q.local,q.utc_s-utc[tr[-1]-FIRST],atol=2.e-8,rtol=0)
            np.testing.assert_allclose(q.age,q.utc_s-utc[anchors[g][-1]-FIRST],atol=2.e-8,rtol=0)
    return e


def audit_example(e,z):
    with np.load(HERE/"example.npz") as data:
        a,b = data["train"].astype(complex),data["test"].astype(complex)
        key = tuple(int(data[k]) for k in ("day","group","section"))
    m = (e.mjd==key[0])&(e.group==key[1])&(e.section==key[2])
    assert m.sum()==len(b)
    # Independent SVD with a different common phase. The complex cross-product cancels it.
    out = []
    for j in range(2):
        x = a[:,:,j].transpose(1,0,2,3).reshape(3,-1,500)
        u = np.linalg.svd(x[0],full_matrices=False)[0][:,0]
        w = np.stack([u.conj()@x[k] for k in range(3)])
        w /= np.linalg.norm(w,axis=-1,keepdims=True)
        out.append(np.sum(b[:,:,j]*w.conj()[None,:,None,:],axis=-1))
    v = np.stack(out,axis=2)
    np.testing.assert_allclose(f.ordinary(v),f.ordinary(z["fresh"][m]),atol=2.e-7,rtol=1.e-6)
    np.testing.assert_allclose(abs(v),abs(z["fresh"][m]),atol=2.e-7,rtol=1.e-6)
    h = f.matched(a)
    direction = f.axes(f.compress(a,h))
    blind = f.project_axis(f.compress(b,h),direction)
    np.testing.assert_allclose(blind**2,z["axis"][m]**2,atol=2.e-7,rtol=1.e-6)
    draws = f.replay(a,b,h,direction,[850201,*key])
    np.testing.assert_allclose(draws,z["replay"][m],atol=2.e-7,rtol=1.e-6)


def verify():
    replay.pin()
    ranges()
    e = plan()
    with np.load(HERE/"projections.npz") as data:
        z = {k:data[k] for k in data.files}
    assert all(len(q)==len(e) and np.isfinite(q).all() for q in z.values())
    assert z["stale"].shape==z["fresh"].shape==z["power"].shape==(len(e),3,2,2)
    assert z["axis"].shape==(len(e),2,2) and z["replay"].shape==(len(e),5)
    np.testing.assert_array_equal(z["stale"][e.section==0],z["fresh"][e.section==0])
    audit_example(e,z)
    q = report(e,z)
    for k,d in q.items():
        compare(k,d)
    assert q["age"].n.sum()==len(e) and q["age"].pairs.sum()==len(q["pairs"])
    assert len(e)==1131 and len(q["pairs"])==563
    assert table("layout").excluded.sum()==72 and table("sections").n_train.sum()==3405
    assert q["forecast"][["recent","recent_hits","recent_blank","old","fresh_hits","stale_hits"]].values.tolist()==[
        [560,468,290,416,341,202],[566,450,293,328,277,132]]
    assert q["forecast"].recent_pass.all() and q["forecast"].age_pass.all()
    assert (q["forecast"].flips==1).all() and (q["groups"].difference>0).all()
    assert q["pairs"][["fresh","fresh_phase","power","stale"]].sum().tolist()==[459,434,300,319]
    assert q["injections"][["blind","oracle","pilot","random_phase"]].sum().tolist()==[764,923,585,543]
    assert not q["signs"].passed.any() and q["signs"].near_agree.tolist()==[306,312]
    assert q["pairs"][["mjd","first"]].drop_duplicates().shape[0]==len(q["pairs"])
    assert q["pairs"][["mjd","second"]].drop_duplicates().shape[0]==len(q["pairs"])
    agreement = check(e,z["axis"])
    compare("agreement",agreement)
    np.testing.assert_allclose(distribution(4,2,2),[1/6,0,4/6,0,1/6])
    for r in agreement.itertuples():
        counts = q["signs"].set_index("mjd").loc[r.mjd]
        assert counts[r.window+"_agree"]==r.observed
    if "--raw" in sys.argv:
        replay.run()
    print("B1937+21 interval choices, paired receivers, chronology and pilot-free axes verified.")


if __name__=="__main__":
    verify()
