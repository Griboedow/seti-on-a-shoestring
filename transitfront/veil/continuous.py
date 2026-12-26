"""Outer bounds for continuous gray masks and convergence of the discrete results."""
from itertools import product

import numpy as np
import pandas as pd

from archive import FMT, ROOT
from envelope import (GRIDS, METALS, N, bounds, coefficients, depth, flux, loss,
                      physical)
from forecast import BANDS


def polynomial(coef):
    raw = np.r_[1-coef.sum(), coef]
    mean = np.sum(raw*4/np.arange(4, 9))
    return raw/mean


def positive_integral(poly):
    roots = np.polynomial.polynomial.polyroots(poly)
    interior = roots.real[(abs(roots.imag) < 1.e-9) & (roots.real > 0) & (roots.real < 1)]
    borders = np.r_[0., np.sort(interior), 1.]
    n = np.arange(4, 9)
    primitive = borders[:, None]**n @ (4*poly/n)
    return np.maximum(0., np.diff(primitive)).sum()


def upper(a, b, x):
    fa, fb = flux(a), flux(b)
    order = np.argsort(fb/fa)[::-1]
    aa = np.cumsum(fa[order])
    bb = np.cumsum(fb[order])
    ind = order[np.clip(np.searchsorted(aa, x), 0, N-1)]
    lam = fb[ind]/fa[ind]
    pa, pb = polynomial(a), polynomial(b)
    bound = lam*x+np.array([positive_integral(pb-l*pa) for l in lam])
    discrete = np.interp(x, np.r_[0., aa], np.r_[0., bb])
    assert np.min(bound-discrete) > -2.e-10
    return np.minimum(1., bound)


def verify(label, ref, second, x, laws, minimum):
    ts, grav = GRIDS[label]
    values = []
    for law, t, g, m in product(laws, ts, grav, METALS):
        a = coefficients(ref, law, t, g, m)
        b = coefficients(second, law, t, g, m)
        if not physical(a) or not physical(b):
            continue
        values.append(upper(a, b, 1-x if minimum else x))
    bound = np.max(values, axis=0)
    if minimum:
        bound = 1-bound
    result = dict(star=label, band_a=ref, band_b=second, minimum=minimum,
                  models=len(values), samples=len(x))
    for count in (512, 4096, 16384):
        low, high, n = bounds(label, ref, second, x, laws, count)
        assert n == len(values)
        discrete = low if minimum else high
        gap = abs(bound-discrete)
        result[f'flux_gap_{count}'] = np.max(gap)
        result[f'mag_gap_{count}'] = np.max(abs(depth(bound)-depth(discrete)))
    return result


if __name__ == '__main__':
    epochs = pd.read_csv(ROOT/'epoch.csv').dropna()
    g = epochs.optical.unique()
    measured = loss(np.r_[.18, .22, .26, g, g-.02])
    out = [verify('KIC', a, b, measured, laws, True) for a, b, laws in BANDS]
    data = pd.read_csv(ROOT/'test.csv').query('test')
    x = np.concatenate([data.max_r, data.stress_r])
    out.append(verify('J1812', 'Sloanr', 'Sloang', x, ('quad', 'four'), False))
    table = pd.DataFrame(out)
    print(table.to_string(index=False))
    table.to_csv(ROOT/'continuous.csv', index=False, float_format=FMT)
