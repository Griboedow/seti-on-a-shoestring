"""Numerical effect of limb darkening, finite baseline and velocity projection."""
from functools import lru_cache

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.special import j0

MAS = np.pi/648000000.
WAVE = 2.16e-6


def mu_moment(low, limb, n):
    return ((1-limb)*(1-low**(n+1))/(n+1) + limb*(1-low**(n+2))/(n+2))


def limit(x, cap, fraction):
    radius = 1+fraction*x
    s = np.minimum(1., (1+fraction*cap)/radius)
    return np.sqrt(np.maximum(0., 1-s*s))


def true_coordinate(measured, cap, fraction, optical=.6):
    """Invert the velocity bias in normalized integrated displacement."""
    x = np.linspace(0., 1., 8193)
    low = limit(x, cap, fraction)
    mean = mu_moment(low, optical, 2)/mu_moment(low, optical, 1)
    accumulated = cumulative_trapezoid(mean, x, initial=0.)
    return np.interp(measured, accumulated/accumulated[-1], x)


@lru_cache(maxsize=3)
def rule(order):
    return np.polynomial.legendre.leggauss(order)


def visibility(z, low, limb, order):
    nodes, weights = rule(order)
    mu = low[:, None]+.5*(1-low[:, None])*(1+nodes)
    w = weights*mu*(1-limb+limb*mu)
    kernel = j0(z[:, None]*np.sqrt(1-mu**2))
    return np.sum(w*kernel, axis=1)/np.sum(w, axis=1)


@lru_cache(maxsize=4)
def inverse(limb, order):
    z = np.linspace(0., 3.8, 8193)
    v = visibility(z, np.zeros_like(z), limb, order)
    assert np.all(np.diff(v) < 0)
    return v[::-1], z[::-1]


def signal(sample, cap, base, gradient, limb=.2, optical=.6, order=32):
    frac = gradient/base
    x = true_coordinate(sample.x, cap, frac, optical) if optical is not None else sample.x
    d = base+x*gradient
    low = limit(x, cap, frac)
    if sample.band == 'k':
        transmission = mu_moment(low, limb, 1)/mu_moment(0., limb, 1)
        diam = d*np.sqrt(transmission)
    else:
        z = np.pi*sample.length*d*MAS/WAVE
        v = visibility(z, low, limb, order)
        vi, zi = inverse(limb, order)
        assert np.min(v) >= vi.min() and np.max(v) <= vi.max()
        diam = d*np.interp(v, vi, zi)/z
    return (diam-base)/gradient


def check(samples, caps):
    base, gradient = samples[0].ordinary[[0, -1]]
    for s in samples:
        for cap in caps:
            test = signal(s, cap, base, gradient, limb=0., optical=None)
            np.testing.assert_allclose(test, np.minimum(s.x, cap), atol=1e-5)
            full = signal(s, cap, base, gradient)
            refined = signal(s, cap, base, gradient, order=64)
            np.testing.assert_allclose(full, refined, atol=1e-8)
