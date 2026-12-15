"""Offline NRT audit, with optional full replay from the original release."""
import sys
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from intensity import HERE, BAD, OFF, bands, windows, products, selections, compare
import reduction
import forecast
import dilution


def independent(name,x,v):
    # Reconstruct the physical angles by real dot and cross products.
    a,b = bands(name)
    n = len(a)
    ang = []
    rng = np.random.default_rng(9987)
    screen = np.exp(2j*rng.uniform(-np.pi,np.pi,x.shape[-1]))
    z = reduction.combine(name,x)
    np.testing.assert_allclose(z,reduction.combine(name,x*screen),rtol=1.e-10,atol=1.e-9)
    for sub in (x[:,0,:,:n],x[:,0,:,n:]):
        p,r = sub[:,0],sub[:,1]
        dot = np.sum(p.real*r.real+p.imag*r.imag,axis=1)
        cross = np.sum(p.imag*r.real-p.real*r.imag,axis=1)
        ang.append(np.rad2deg(np.arctan2(cross,dot))/2)
    np.testing.assert_allclose(np.column_stack(ang),forecast.angle(z[:,0]),atol=1.e-10)
    r = np.exp(2j*np.deg2rad(rng.uniform(-24,24,len(x))))
    changed = x.copy()
    changed[:,0,0] *= r[:,None]
    np.testing.assert_allclose(reduction.combine(name,changed)[:,0],z[:,0]*r[:,None],
                               rtol=1.e-10,atol=1.e-9)
    # Independently tabulate the overlap null by SciPy rather than combinations.
    u = np.column_stack(ang)>0
    p = np.ones(1)
    for j in range(0,len(u),16):
        s,t = u[j:j+16].T
        m,k = int(s.sum()),int(t.sum())
        i = np.arange(max(m+k-len(s),0),min(m,k)+1)
        mass = np.zeros(len(s)+1)
        mass[len(s)-m-k+2*i] = hypergeom.pmf(i,len(s),m,k)
        p = np.convolve(p,mass)
    q = pd.read_csv(HERE/"partitions.csv").set_index("burst").loc[name]
    matches = int((u[:,0]==u[:,1]).sum())
    assert matches==q.original
    np.testing.assert_allclose([p[:matches+1].sum(),p[matches:].sum()],[q.lower,q.upper],atol=1.e-11)
    idx = list(reduction.indices(name,v))
    assert len(idx)==len(u)
    limits = set(range(*OFF[name]))
    used = np.concatenate([on[0] for on,_ in idx])
    assert len(used)==len(np.unique(used))
    for on,off in idx:
        assert set(on[1]).isdisjoint(used)
        assert set(np.hstack(off))<=limits
        assert set(off[0]).isdisjoint(off[1])
    np.testing.assert_allclose(v[:,slice(*OFF[name])].std(axis=1),1.,atol=1.e-9)


def check():
    reduction.locked()
    with np.load(HERE/"profiles.npz") as profiles,np.load(HERE/"sums.npz") as data:
        t = selections(profiles)
        assert t.keep.all() and t.groupby("burst").size().tolist()==[85,54,13]
        assert [sum(map(len,bands(k))) for k in BAD]==[102,93,103]
        for name in BAD:
            independent(name,data[name],profiles[name])
        a,b,c,d = forecast.run(data)
    e = forecast.summary(d)
    f,g,h = dilution.run()
    for key,v in zip(("sky","directions","angles","trials","summary","fractions","partitions","dilution"),
                     (a,b,c,d,e,f,g,h)):
        compare(key,v)
    assert not a.passed.any() and (b[b.horizon==1].predicted==b[b.horizon==1].n).all()
    assert (b[b.horizon==2].predicted==0).all()
    assert e[e.generator=="map"].joint.tolist()==[57,64,64,64]
    assert not e[e.generator!="map"].joint.any()
    full = h[(h.model=="full")&(~h.informed)]
    pd.testing.assert_frame_equal(e[e.scale==12].reset_index(drop=True),
                                  full[e.columns].reset_index(drop=True))
    assert len(d)==2*4*(64*5+1) and len(f)==139
    assert np.all(f.f.between(0.,1.))
    if "--raw" in sys.argv:
        products()
        reduction.products()
    print("NRT peak selection, local phase, sign null, injected rules and partial rotations verified.")


if __name__=="__main__":
    check()
