"""Reproduce the controls and test indexing, reference rotation and phase conventions."""
import numpy as np
from study import BASE, CUT, EPOCH, N, WINDOWS, evaluate, models, pump, run, support


def rotation():
    # IDI3's GSTIA0 advances by one day relative to IDI1/2 despite the same RDATE.
    # Estimate sidereal time from the actual Julian date and rounded UT1-UTC.
    x,y,z = 3822625.9296,-154105.4893,5086486.1278
    longitude = np.rad2deg(np.arctan2(y,x))
    latitude = np.arctan2(z,np.hypot(x,y)*(1-0.00669438))
    dec = np.deg2rad(42.6228396183565)
    elapsed = EPOCH + 4*np.arange(N)
    days = 2453893.5 - 2451545.0 + (elapsed+.2)/86400
    ha = np.deg2rad((280.46061837 + 360.98564736629*days)%360+longitude+50.34330369731869)
    pa = np.arctan2(np.sin(ha), np.tan(latitude)*np.cos(dec)-np.sin(dec)*np.cos(ha))
    step = np.diff(np.rad2deg(np.unwrap(2*pa)))
    assert .063<step.min()<.065 and .108<step.max()<.110 and 9*np.ptp(step)<.42


def proxy(d):
    # Direct ratios times denominator power, independent of the matrix computation.
    p, mask, control = d["proxy"]
    for s,k in WINDOWS.items():
        with np.load(BASE/("baseline.npz" if s=="C" else "repeat_baseline.npz")) as b:
            x = b[s]
        ix = k+np.array([j for j in range(128) if j%4!=2])
        assert mask[ix].all() and not mask[k+2:k+128:4].any()
        for j,y in enumerate((p,control["plus90"])):
            a = x[:,j]
            rr,ll,rl,lr = np.moveaxis(a[...,0].astype(float)+1j*a[...,1],2,0)
            q = np.stack([(rl*ll.conj()+rr*lr.conj()).sum(axis=1),
                          (rl*rr.conj()+ll*lr.conj()).sum(axis=1)])
            np.testing.assert_allclose(q,y[:,ix],atol=2e-13)
    np.testing.assert_array_equal(mask,d["matched"][1])


def packets(name,z,mask):
    q = np.angle(z)
    results, stats = evaluate(q,mask,CUT)
    assert not results["primary"].any() and results["long"] is None
    if name!="stations":
        assert results["optional"] is None
    for i,((starts,n),stat) in enumerate(zip(support(mask,CUT),stats)):
        lo,hi = ((0,CUT),(CUT,N))[i]
        t = [j for j in range(0,N-3,4) if j>=lo and j+3<hi and all(mask[j+b] for b in (0,1,3))]
        np.testing.assert_array_equal(t,starts["packets"])
        for lag in (1,2,31):
            np.testing.assert_array_equal([j for j in t if j+lag*4 in t],starts[f"lag{lag}"])
        if name=="stations":
            assert (len(t),n["lag1"],n["lag2"],n["lag31"])==(63,61,59,(1,21)[i])
        else:
            assert t==list(range((0,700)[i],(128,828)[i],4))
        # Unwrapped drive increments are never required for the phase decision.
        with np.errstate(invalid="ignore"):
            u = z/abs(z)
        r = u[:,t]**2*u[:,np.add(t,1)].conj()**3*u[:,np.add(t,3)]
        np.testing.assert_allclose((r**2).real.mean(axis=1).min(),stat["cos2"][0])
        np.testing.assert_allclose(abs((r**4).real.mean(axis=1)).max(),stat["cos4"][0])
        j = starts["lag1"]
        e = u[:,:-1]**2*u[:,1:]
        b = e[:,j+4]*e[:,j+3].conj()
        f = e[:,j+3]*e[:,j].conj()
        if i==0:
            mu = b.mean(axis=1,keepdims=True)
            mu = mu/abs(mu)
        np.testing.assert_allclose((b*mu.conj()).real.mean(axis=1).min(),stat["b"][0])
        np.testing.assert_allclose((f*mu.conj()**3).real.mean(axis=1).min(),stat["f"][0])


def changes(q,mask):
    offset = np.zeros((2,N))
    rng = np.random.default_rng(62529)
    for k in WINDOWS.values():
        offset[:,k:k+128] = rng.uniform(-np.pi,np.pi,(2,1))
    first,scores = evaluate(q,mask,CUT)
    shifted,altered = evaluate(q+offset,mask,CUT)
    bad = q.copy()
    bad[...,2::4] = np.nan
    keep = mask.copy()
    keep[2::4] = False
    partial,missing = evaluate(bad,keep,CUT)
    assert partial["combined"] is None and partial["optional"] is None
    for k,a in first.items():
        np.testing.assert_array_equal(a,shifted[k])
        if k not in ("optional","combined"):
            np.testing.assert_array_equal(a,partial[k])
    for a,b,c in zip(scores,altered,missing):
        for k,value in a.items():
            np.testing.assert_allclose(value,b[k],atol=2e-11,rtol=0)
            if k not in ("curvature","cancellation"):
                np.testing.assert_array_equal(value,c[k])


def verify():
    d,_ = run()
    rotation()
    proxy(d)
    for name,(z,mask,off) in d.items():
        packets(name,z,mask)
        q = np.angle(z)
        for x in (z,*off.values()):
            changes(np.angle(x),mask)
        for model,x in models(N,3508):
            changes(q+x,mask)
        changes(q+pump()[:N],mask)
    print("Station, matched and visibility-derived trials verified offline on 828 native ticks.")


if __name__=="__main__":
    verify()
