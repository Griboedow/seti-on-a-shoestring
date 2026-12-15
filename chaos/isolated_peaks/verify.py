"""Audit timing, actual signal support, conditional probabilities and communication trials."""
import sys
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import angles
import audit
from acquire import SPEC, FRAMES
from intensity import HERE, EDGE, H, compare, products, exposures
from detector import pa


def one_null(z):
    p = np.ones(1)
    for k in range(0,len(z),16):
        a,b = z[k:k+16].imag.T>0
        n,m,r = len(a),int(a.sum()),int(b.sum())
        j = np.arange(max(0,m+r-n),min(m,r)+1)
        v = np.zeros(n+1)
        v[n-m-r+2*j] = hypergeom.pmf(j,n,m,r)
        p = np.convolve(p,v)
    matches = int(((z[:,0].imag>0)==(z[:,1].imag>0)).sum())
    return matches,p[matches:].sum()


def audit_windows(a,t):
    np.testing.assert_array_equal(a["spin"],list(SPEC))
    assert a["v"].shape==(128,3,2*H) and a["q"].shape==(128,2*H)
    assert a["q"].max()<=16
    np.testing.assert_allclose(a["v"][:,:,EDGE].std(axis=2,dtype=float),1.,atol=1.e-7)
    assert set(FRAMES["A"]).isdisjoint(FRAMES["B"])
    g = list(angles.gates(a))
    assert len(g)==len(t)
    for row,(n,x,y,u,v) in zip(t.itertuples(),g):
        assert row.spin==n and row.offset==x[48]-H and len(x)==96
        assert set(u).isdisjoint(v) and set(np.r_[u,v])<=set(EDGE)
        assert len(u)==len(x) and len(v)==len(y)
        others = t.loc[t.spin==n,"offset"].to_numpy()+H
        assert np.min(np.abs(others[:,None]-y[None,:]))>96
        assert not set(np.r_[x,y]).intersection(EDGE)
        idx = np.flatnonzero(a["spin"]==n)[0]
        profile = a["v"][idx,2].astype(float)
        l,r = np.split(y,[row.left])
        slope = (profile[r].mean()-profile[l].mean())/(r.mean()-l.mean())
        base = profile[l].mean()+slope*(x.mean()-l.mean())
        np.testing.assert_allclose(np.clip(1.-base/profile[x].mean(),0.,1.),row.f,atol=1.e-12)


def check():
    angles.locked()
    audit.pilots("--raw" in sys.argv)
    meta = audit.metadata()
    assert len(meta)==183 and sum(v["count"] for v in meta.values())==1943299024
    with np.load(HERE/"intensity.npz") as file:
        data = dict(file)
    results = exposures(data)
    for k,t in zip(("peaks","rotations","exposure"),results):
        compare(k,t)
    peaks = results[0]
    t = peaks[peaks.keep].reset_index(drop=True)
    audit_windows(data,t)
    assert results[-1].passed.all() and results[-1].usable.tolist()==[105,106]
    with np.load(HERE/"linear.npz") as f:
        p = f["p"]
    assert p.shape==(211,4,8)
    z = angles.calibrated(p)
    # Independent dot and cross product calculation, with an arbitrary static screen.
    x,y = p[:,::2],p[:,1::2]
    dot = x.real*y.real+x.imag*y.imag
    cross = x.imag*y.real-x.real*y.imag
    for j in (0,1):
        a = np.arctan2(cross[:,:,j::2].sum(axis=-1),dot[:,:,j::2].sum(axis=-1))*90./np.pi
        np.testing.assert_allclose(a,pa(z[:,:,j]),atol=1.e-9)
    rng = np.random.default_rng(1284)
    screen = np.exp(1j*rng.uniform(-np.pi,np.pi,size=(211,1,8)))
    np.testing.assert_allclose(z,angles.calibrated(p*screen),atol=1.e-9)
    r = angles.run()
    for k,v in zip(angles.KEYS,r):
        compare(k,v)
    for q in r[0].itertuples():
        m = t.group==q.group
        n,u = one_null(z[m,0])
        assert n==q.agree
        np.testing.assert_allclose(q.upper,u,atol=1.e-10)
    assert len(r[3])==2*2*(5*64+1)
    assert len(r[5])==2*26*5*4*5
    assert not r[0].passed.any()
    if "--raw" in sys.argv:
        products()
        angles.save()
    print("Vela phase selection, 211 accepted peaks, angle nulls and all five encoders verified.")


if __name__=="__main__":
    check()
