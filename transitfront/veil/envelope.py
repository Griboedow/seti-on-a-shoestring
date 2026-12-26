"""Bounds on the color of missing light for any common mask over a photosphere."""
from functools import lru_cache
from itertools import product

import numpy as np
from scipy.io import readsav

from archive import checked

GRIDS = {'KIC': (range(4250, 5251, 250), (2.5, 3., 3.5)),
         'J1812': (range(3750, 8501, 250), (2.5, 3.5, 4.5))}
METALS = (-1., 0., .5)
N = 4096


def loss(delta):
    return -np.expm1(-.4*np.log(10)*np.asarray(delta))


def depth(blocked):
    return -2.5*np.log10(1-np.minimum(blocked, 1.-1.e-14))


@lru_cache(maxsize=24)
def table(band, law):
    suffix = '.nonlin' if law == 'four' else ''
    return readsav(checked(f'ATLAS.L.2.{band}{suffix}.sav'))


def coefficients(band, law, temperature, gravity, feh):
    if band == 'uniform':
        return np.zeros(4)
    tab = table(band, law)
    cell = tuple(np.flatnonzero(tab[k] == value).item() for k, value in
                 [('fehs', feh), ('teffs', temperature), ('loggs', gravity)])
    if law == 'four':
        return np.array([tab[f'nla{i}'][cell] for i in range(1, 5)])
    a, b = tab['quadlda'][cell], tab['quadldb'][cell]
    return np.array([0., a+2*b, 0., -b])


def physical(coef):
    # The limb profile is an exact quartic in sqrt(mu). Check both endpoints
    # and all interior real extrema, including possible upturns near the limb.
    if not np.all(np.isfinite(coef)):
        return False
    poly = np.r_[1-coef.sum(), coef]
    roots = np.polynomial.polynomial.polyroots(coef*np.arange(1, 5))
    interior = roots.real[(abs(roots.imag) < 1.e-10) & (roots.real > 0) & (roots.real < 1)]
    values = np.polynomial.polynomial.polyval(np.r_[0., 1., interior], poly)
    return bool(np.min(values) >= 0.)


@lru_cache(maxsize=8)
def basis(count):
    # Uniform projected area coordinate u = mu^2. The four terms are u^(k/4).
    edge = np.linspace(0., 1., count+1)
    exponent = 1.+np.arange(1, 5)[:, None]/4.
    return np.diff(edge**exponent/exponent, axis=1)


def flux(coef, count=N):
    weights = (1-coef.sum())/count+coef @ basis(count)
    assert np.min(weights) > 0
    return weights/weights.sum()


def envelope(a, b, x):
    """Fractional knapsack. Return min and max losses in B for coverage x in A."""
    order = np.argsort(b/a)
    cum_a = np.r_[0., np.cumsum(a[order])]
    cum_b = np.r_[0., np.cumsum(b[order])]
    cum_a[-1] = cum_b[-1] = 1.
    values = np.clip(np.asarray(x), 0., 1.)
    return np.interp(values, cum_a, cum_b), 1.-np.interp(1.-values, cum_a, cum_b)


def bounds(label, ref, second, x, laws=('quad', 'four'), count=N):
    t, g = GRIDS[label]
    mins, maxes, keys = [], [], []
    for law, temp, gravity, feh in product(laws, t, g, METALS):
        a = coefficients(ref, law, temp, gravity, feh)
        b = coefficients(second, law, temp, gravity, feh)
        if not physical(a) or not physical(b):
            continue
        lo, hi = envelope(flux(a, count), flux(b, count), x)
        mins.append(lo)
        maxes.append(hi)
        keys.append((law, temp, gravity, feh))
    return np.min(mins, axis=0), np.max(maxes, axis=0), len(keys)
