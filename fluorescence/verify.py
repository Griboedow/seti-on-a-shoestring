"""Numerical disk integral, independent photon budget and observation checks."""
import numpy as np
import pandas as pd

from photons import ROOT, sample, lambert, geometry, MAS, TIME


def integrate(alpha):
    # Observer on +z, star in the xz plane. Equal projected area elements in
    # (r², azimuth) on the visible disk. Integrate illumination mu_star.
    r2 = (np.arange(1000)+.5)/1000.
    phi = (np.arange(1500)+.5)*2*np.pi/1500.
    mu = np.sqrt(1-r2)[:,None]*np.cos(alpha)+np.sqrt(r2)[:,None]*np.cos(phi)*np.sin(alpha)
    return 1.5*np.maximum(0,mu).mean()


def verify():
    stats = pd.read_csv(ROOT/'photometry.csv').iloc[0]
    nearby = pd.read_csv(ROOT/'nearby.csv')
    g = nearby[abs(nearby.time-TIME)<3/1440]
    assert g.loc[g.sap.idxmax(),'quality']==512 and len(g)==3
    np.testing.assert_allclose(g.sap.max()/stats.rate-1,stats.strongest_fraction,atol=1.e-9)
    np.testing.assert_allclose(g[g.quality==0].sap.max()/stats.rate-1,stats.peak_fraction,atol=1.e-9)
    for angle in [0.,.3,.7,1.,1.4,1.9,2.4,2.9,np.pi]:
        assert abs(integrate(angle)-lambert(angle))<1e-5
    choices = pd.read_csv(ROOT/'resolved.csv')
    for p in sample().itertuples():
        f,delay,sep = geometry(p,np.array([0.,np.pi/2,np.pi]))
        # Total photons intercepted at the orbit, redistributed as a Lambert sphere.
        radial = p.pl_radj*71492000./(p.pl_orbsmax*149597870700.)
        intercepted = 10.**23.3*171.e-9/(6.62607015e-34*299792458.)*radial**2/4
        expected = 8/3*intercepted/(4*np.pi*(p.sy_dist*3.08567758149e16)**2)
        np.testing.assert_allclose(expected,f)
        np.testing.assert_allclose(delay[0],p.max_delay_circular_s)
        np.testing.assert_allclose(sep[1],1e3*p.pl_orbsmax/p.sy_dist)
        rows = choices[(choices.planet==p.pl_name)&choices.counts.notna()]
        assert (rows.mas>=rows.iwa_mas).all() and (rows.delay_s>=10).all()
        assert (rows[rows.model=='center'].phase>90).all()
    table = pd.read_csv(ROOT/'tess_budget.csv')
    assert table.scatter_units.max()<.01
    print('Checked disk integration, time window, phase constraints and independent photon budget.')


if __name__=='__main__':
    verify()
