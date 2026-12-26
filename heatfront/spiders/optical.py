"""Apparent companion surfaces in the circular, synchronous Roche approximation."""
from math import hypot, pi, sqrt
from statistics import NormalDist

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar

from limits import flux_power


def silhouette(q,fc,n):
    # Unit separation, companion at the origin, pulsar at x=1.
    l1 = brentq(lambda x: (1-x)**-2 - q/x**2 + (1+q)*x-1,1e-4,.75)
    def potential(x,r,c2):
        return (1/hypot(1-x,r)+q/hypot(x,r)
                +.5*(1+q)*((x-1/(1+q))**2+r*r*c2))
    nose = fc*l1
    level = potential(nose,0,0)
    # By symmetry sample one quadrant. Optimize apparent radius on each meridian.
    from scipy.special import roots_legendre
    nodes,weights=roots_legendre(n)
    def edge(c2):
        def rho(x):
            return brentq(lambda r: potential(x,r,c2)-level,0,2*l1)
        def tangent(x):
            return rho(x)/(1-x)
        out = minimize_scalar(lambda x:-tangent(x),bounds=(1e-8,nose*(1-1e-8)),
                              method="bounded",options={"xatol":1e-10})
        assert out.success and .00001<out.x<nose
        # The tangent point is between the companion center and the nose.
        # The rear hemisphere cannot reach these angles. Verify tangency.
        t=-out.fun
        on_ray = lambda x: potential(x,(1-x)*t,c2)
        assert abs(on_ray(out.x)-level)<1e-10
        assert abs(on_ray(out.x+1e-6)-on_ray(out.x-1e-6))<1e-9
        return 1-1/sqrt(1+t*t)
    solid_fraction = np.dot(weights,[edge(v) for v in np.cos(.25*pi*(1+nodes))**2])/4
    return l1,solid_fraction


def calculate(o,g):
    q = o.mc/1.5
    l1,f = silhouette(q,o.fc,24)
    coarse = silhouette(q,o.fc,12)[1]
    full = silhouette(q,1.,24)[1]
    upper = silhouette((o.mc+o.mc_plus)/1.5,o.fc+o.fc_plus,24)[1]
    sphere = .5*(1-sqrt(1-(l1*o.fc)**2))
    assert f<upper<full and f<sphere and abs(f-coarse)<1e-9
    delta = g.bright-g.faint
    lat = flux_power(g.d_kpc,delta)
    opt = flux_power(o.d_kpc,delta)
    z = NormalDist().inv_cdf(1-.05/43)
    timing = 4*pi**2 * 1e45*g.pdot_1e20*1e-20/(g.spin_ms*.001)**3 * 1e-33
    stress = lambda err: flux_power(o.d_kpc-o.d_minus,max(delta-z*err,0.))/(2*timing*upper)
    return dict(name=o.name,l1=l1,intercept=f,full_lobe=full,sphere=sphere,
                lat_gain=lat/(g.edot_1e33*f),new_dist=opt/(g.edot_1e33*f),
                optical_gain=opt/(o.E33*f),full_gain=opt/(o.E33*full),
                after_heat=opt/((o.E33-o.heat33)*f),
                stress=stress(hypot(g.s_bright,g.s_faint)),corr=stress(g.s_bright+g.s_faint))


if __name__=="__main__":
    opt=pd.read_csv("optical.csv")
    lat=pd.read_csv("inputs.csv").set_index("name")
    result=pd.DataFrame([calculate(row,lat.loc[row.name]) for row in opt.itertuples()])
    print(result.to_string(index=False))
    result.to_csv("silhouette.csv",index=False,float_format="%.8g")
