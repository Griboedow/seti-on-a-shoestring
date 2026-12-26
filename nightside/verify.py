"""Numerical check of a blackbody envelope and independent eclipse geometry."""
import numpy as np
import pandas as pd
from physics import ROOT,C2,X,factor,overlap


def verify():
    from scipy.integrate import quad
    cat = pd.read_csv(ROOT/'catalog.csv')
    z = np.linspace(.7,1.3,25)
    for k in [.01,.1,.25]:
        def truth(d):
            lo = max(-1.,d-k)
            hi = min(1.,d+k)
            if lo>=hi:
                return 0.
            def height(x):
                return 2*np.sqrt(max(0.,min(1.-x*x,k*k-(x-d)**2)))
            cut = (1-k*k+d*d)/(2*d)
            return quad(height,lo,hi,points=[cut] if lo<cut<hi else None,epsabs=1e-12)[0]/(np.pi*k*k)
        np.testing.assert_allclose(overlap(z,k),[truth(d) for d in z],atol=1.e-6)
    assert 3.92<X<3.93
    for band in [(420,900),(350,1050)]:
        w = np.linspace(*band,601)
        response = np.stack([np.ones(len(w))]+[np.exp(-.5*((w-m)/5.)**2) for m in np.linspace(*band,7)])
        def photons(t):
            t = t[:,None]
            return 1./(np.expm1(C2/(w*t))*(w*t)**4)
        planet = photons(np.geomspace(150,1.e5,1000)) @ response.T
        stars = cat.teff.to_numpy()
        starlight = photons(stars) @ response.T
        rel = planet.max(0)/starlight
        assert np.all(rel.max(1)<=[factor(t,band)*(1+1e-10) for t in stars])
    assert (cat.stress>cat.bound).all()
    for stage in ['early','late']:
        o = pd.read_csv(ROOT/f'{stage}_orbits.csv.gz')
        assert (o.max_hidden>=.8).all() and (o.penalty<=5).all()
        assert not o.duplicated(['kepid','cycle']).any()
        np.testing.assert_allclose(o.n_exact,1.)
        np.testing.assert_allclose(o.d_exact,.5)
        np.testing.assert_allclose(o.n_day,0.,atol=1.e-9)
        s = pd.read_csv(ROOT/f'{stage}_results.csv')
        q = pd.read_csv(ROOT/f'{stage}_quarters.csv')
        for r in s.itertuples():
            g = q[q.kepid==r.kepid]
            assert len(g)>=3 and g.channel.nunique()>=2
            assert np.isclose(g.night.mean(),r.night)
            assert np.isclose((r.night-r.bound)/r.error,r.z)
            assert bool(r.passed)==bool(r.z>=3 and r.day>0 and g.night.min()>r.bound)
    trials = pd.read_csv(ROOT/'trials.csv.gz')
    assert np.array_equal(trials.both,trials.passed_early&trials.passed_late&trials.consistent)
    rec = pd.read_csv(ROOT/'recovery.csv')
    for r in rec.itertuples():
        t = trials[(trials.model==r.model)&(trials.level==r.level)]
        assert len(t)==r.hosts and t.both.sum()==r.both and t.stress_both.sum()==r.stress
    info = pd.read_csv(ROOT/'information.csv')
    assert (info.maximum<=info.ceiling+1e-10).all()
    assert (info.partial<=info.raw+1e-10).all() and info.cycles.sum()==8428
    np.testing.assert_allclose(info.needed*info.projected,2500.)
    sub = pd.read_csv(ROOT/'substitution.csv.gz')
    assert np.array_equal(sub.planet & sub.both,sub.overlap)
    for r in pd.read_csv(ROOT/'impostors.csv').itertuples():
        t = sub[(sub.model==r.model)&(sub.level==r.level)]
        assert t.planet.sum()==r.planet and t.both.sum()==r.star and t.overlap.sum()==r.common
    print('Checked disk overlap, passive energy limits, phase fits and all paired insertions.')


if __name__=='__main__':
    verify()
