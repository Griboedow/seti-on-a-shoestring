"""Reproduce the geometry, energy and clock-transfer calculations from inputs.csv."""
import csv
from math import hypot, log1p, pi, radians, sin, sqrt
from statistics import NormalDist

import numpy as np
from astropy.constants import GM_sun, c, kpc
from scipy.optimize import brentq
from scipy.special import j0, j1


def geometry(a1, pb, inc, mass):
    # Observed projected distance in light-seconds and orbital period in days.
    rhs = (2*pi / (86400*pb))**2 * (c.value*a1 / sin(radians(inc)))**3 / (GM_sun.value*mass)
    q = brentq(lambda x: x**3 / (1+x)**2 - rhs, 0, 3)
    v = q**(1/3)
    r = 0.49*v*v / (0.6*v*v + log1p(v))
    fraction = (1-sqrt(1-r*r))/2
    return q, r, fraction


def flux_power(d, flux):
    """4 pi d^2 F in 10^33 erg/s from kpc and 10^-12 erg/cm^2/s."""
    return 4*pi*(kpc.cgs.value*d)**2 * flux*1e-45


def delays(a1, q, pb, spin, n):
    # Phi runs over companion emission times. A constant pulsar-companion path
    # rotates the complex coefficient, without affecting its magnitude.
    phi = (2*pi/n) * np.arange(n)
    om = 2*pi / (pb*86400)
    projected = a1/q * np.cos(phi)
    tau = -projected
    for _ in range(6):
        tau = -projected - a1*np.cos(phi + om*tau)
    assert np.max(abs(tau + projected + a1*np.cos(phi + om*tau))) < 1e-12
    wave = np.exp(2j*pi*tau/spin)
    # Triangle and Cauchy-Schwarz for arbitrary phase, modulation depth <= 1.
    harmonic = hypot(abs((np.cos(phi)*wave).mean()), abs((np.sin(phi)*wave).mean()))
    return abs(wave.mean()) + harmonic


def calculate(name, spin_ms, pdot_1e20, pb_d, a1_lts, d_kpc, d_minus, edot_1e33,
              i_deg, i_low, bright, s_bright, faint, s_faint):
    spin = spin_ms * 1e-3
    apparent = 4*pi**2 * 1e45 * pdot_1e20*1e-20 / spin**3 * 1e-33
    power = edot_1e33 or apparent
    q, r, f = geometry(a1_lts, pb_d, i_deg, 1.4)
    d = d_kpc-d_minus
    f2 = geometry(a1_lts, pb_d, i_low, 1.2)[2]
    delta = bright-faint
    sigma = hypot(s_bright, s_faint)
    z = NormalDist().inv_cdf(1-0.05/43)
    need = flux_power(d_kpc, delta) / power
    assert 0 < need < 0.5
    ratio = need/f
    distance_only = ratio * (d/d_kpc)**2
    power_only = ratio * power/(2*apparent)
    stress = lambda s: flux_power(d, max(delta - z*s, 0))/(2*apparent*f2)
    projected = a1_lts * (1+1/q)
    phase = 2*pi*projected/spin
    check = [delays(a1_lts, q, pb_d, spin, 2**k) for k in (16, 17)]
    assert abs(check[1]-check[0]) < 1e-10
    return dict(name=name, q=q, R_over_a=r, intercept=f, excess_over_power=need,
                gain=ratio, radius_over_R=2*sqrt(need*(1-need))/r,
                d_equal_kpc=d_kpc/sqrt(ratio), low_d=distance_only,
                high_power=power_only, favorable=stress(sigma),
                anticorr=stress(s_bright+s_faint), light_s=projected,
                T_slow=hypot(j0(phase), j1(phase)), T_bound=check[1])


if __name__ == "__main__":
    with open("inputs.csv") as f:
        rows = [calculate(**{key: val if key == "name" else float(val or 0)
                             for key,val in row.items()}) for row in csv.DictReader(f)]
    assert len(rows) == 7
    with open("limits.csv", "w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: v if k == "name" else f"{v:.6g}" for k, v in row.items()})
