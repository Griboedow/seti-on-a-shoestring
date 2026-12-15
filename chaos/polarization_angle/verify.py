"""Verify product geometry, exact packet continuation and independently frozen checks."""
import sys
import re
import numpy as np
import pandas as pd
from angle import group, polarization, pair, series, classify, NAMES
from intake import HERE, SEQ, N, FIELD, MIXERS, jobs, fetch, load, raw, reduce, advance, pin
from experiment import run
import challenge


def compare(name,d):
    pd.testing.assert_frame_equal(d,pd.read_csv(HERE/(name+".csv")),check_exact=False,
                                  check_dtype=False,rtol=2.e-6,atol=1.e-10)


def dot(x,y):
    # This identity uses the complex inner product directly, without Stokes parameters.
    z = np.sum(x.conj()*y,axis=0)
    a = np.sum(abs(x)**2,axis=0)
    b = np.sum(abs(y)**2,axis=0)
    return 2*abs(z)**2/(a*b)-1


def check_example(data):
    x,y = data["example"].astype(complex)
    n = len(x[0])
    p,q = polarization(x)[1],polarization(y)[1]
    direct = dot(x,y)
    np.testing.assert_allclose(direct,(p*q).sum(axis=0),atol=1.e-10)
    np.testing.assert_allclose(group(direct),series(data)[0,:n//8],atol=1.e-10)
    np.testing.assert_allclose(pair(p,q),data["terms"][:,:,0,:n//8],atol=1.e-10)
    # Check rotations that mix receptors and change independently at every time step.
    rng = np.random.default_rng(53518)
    z = rng.normal(size=(n,2,2))+1j*rng.normal(size=(n,2,2))
    r,_ = np.linalg.qr(z)
    def mix(m,v):
        return np.einsum("tij,jt->it",m,v)
    u,v = mix(r,x),mix(r,y)
    np.testing.assert_allclose(dot(u,v),direct,atol=1.e-10)
    a,b = polarization(u)[1],polarization(v)[1]
    np.testing.assert_allclose((a*b).sum(axis=0),direct,atol=1.e-10)
    assert np.std((group(a)*group(b)).sum(axis=0)-(group(p)*group(q)).sum(axis=0))>.01
    r = np.repeat(r[::8],8,axis=0)
    a,b = [polarization(mix(r,k))[1] for k in (x,y)]
    np.testing.assert_allclose((group(a)*group(b)).sum(axis=0),
                               (group(p)*group(q)).sum(axis=0),atol=1.e-10)
    for mult,key in ((.7,0),(1.3,1)):
        m = x.copy()
        m[1] *= mult
        g = pair(polarization(m)[1],q)
        np.testing.assert_allclose(g[:,0]+g[:,1],data["gain"][key,:,:n//8],atol=1.e-10)
    theta = rng.uniform(-np.pi,np.pi,N//8)
    m = x.copy()
    m[1] *= np.exp(1j*np.repeat(theta[:n//8],8))
    g = pair(polarization(m)[1],q)
    np.testing.assert_allclose(g[:,0]+g[:,1],series(data,angle=theta)[:,:n//8],atol=1.e-10)
    np.testing.assert_allclose(data["alternating"][0],series(data)[0],atol=1.e-10)


def ranges(full):
    f = pd.read_csv(HERE/"files.csv")
    assert set(f.id)=={7067,7077,7089,7095,7105,7117}
    assert not set(f.id).intersection(pd.read_csv(raw.HERE/"files.csv").id)
    assert len(set(f.url))==6 and f.md5.str.fullmatch("[0-9a-f]{32}").all()
    assert all(v["node"]==3 and v["channel"]==7 for v in MIXERS.values())
    total = 0
    for stage in "ABC":
        assert advance(stage)==(SEQ[stage]-1)*64576
        for field in FIELD:
            t = pd.read_csv(HERE/f"{stage}_{field}_ranges.csv")
            assert len(t)==128
            spans = []
            for r,job in zip(t.to_dict("records"),jobs(stage,field),strict=True):
                rec,k,ch = job
                assert rec["url"].endswith(f".{SEQ[stage]:04d}.raw")
                lo,hi = raw.offsets(*job)
                assert [r[q] for q in ("id","block","channel","first","last","packet")] == [
                    rec["id"],k,ch,lo,hi,(SEQ[stage]*128+k)*16144 if ch<0 else -1]
                assert re.fullmatch("[0-9a-f]{64}",r["sha256"]) and 0<=lo<hi<int(rec["size"])
                spans.append((lo,hi))
                total += hi-lo+1
                if full:
                    assert fetch(job,offline=True)==r
            assert all(a[1]<b[0] for a,b in zip(spans,spans[1:]))
            d = load(stage,field)
            assert d["terms"].shape==(2,3,3,N//8) and all(np.isfinite(v).all() for v in d.values())
            check_example(d)
            if full:
                original = reduce(stage,field)
                for k,v in original.items():
                    np.testing.assert_allclose(v,d[k],rtol=1.e-6,atol=2.e-8)
    assert total==384*(516608+6400)


def sky():
    table,null,geo = run()
    for k,t in zip(("measurements","nulls","geometry"),(table,null,geo)):
        compare(k,t)
    assert len(table)==6 and len(null)==398 and len(geo)==6
    assert (null.maximum==null[["instant","eight"]].max(axis=1)).all()
    for r in table.to_dict("records"):
        assert r["passed"] == classify(r)
        assert r["exceed"] == ((null.stage==r["stage"]) & (null.maximum>=r["edge"])).sum()
    assert set(table.receiver)==set(NAMES)


def injections(full):
    pin("challenge.json",challenge.DESIGN)
    t = pd.read_csv(HERE/"trials.csv")
    assert len(t)==1408
    for k in NAMES:
        a = t[t.receiver==k]
        assert list(zip(a.kind,a.degree,a.width//8,a.trial))==challenge.jobs()
    assert (t.passed<=t.preliminary).all() and (t.errors<=t.bits).all()
    d = abs((t.origin-t.start+t.width/2)%t.width-t.width/2)
    assert np.array_equal(t.clock,(t.selected==t.width)&(d<=t.width/8))
    assert np.array_equal(t.acquired,t.clock & t.passed)
    assert t[~t.acquired].bits.sum()==0
    compare("sensitivity",challenge.summary(t))
    if full:
        challenge.run()
    else:
        ix = list(range(0,len(challenge.jobs()),57))
        a = pd.DataFrame([r for j in ix for r in challenge.trial(challenge.jobs()[j])])
        b = t.iloc[[i for j in ix for i in (2*j,2*j+1)]].reset_index(drop=True)
        pd.testing.assert_frame_equal(a,b,check_dtype=False,check_exact=False)


if __name__=="__main__":
    ranges("--raw" in sys.argv)
    sky()
    injections("--all-trials" in sys.argv)
    print("768 GBT ranges, simultaneous Stokes invariants, 398 phase surrogates and 1,408 trials verified.")
