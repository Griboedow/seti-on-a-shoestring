"""Conservative feasibility test for a common calibration and constant blends."""
from itertools import product
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import linprog, OptimizeWarning

from archive import FMT, ROOT
from continuous import polynomial, positive_integral
from envelope import GRIDS, METALS, coefficients, flux, loss, depth, physical
from forecast import baseline, photometry, red_anchor

LAMBDA = np.geomspace(.25, 4., 81)


def constraints():
    temps, gravity = GRIDS['J1812']
    profiles = []
    for law, t, g, m in product(('quad', 'four'), temps, gravity, METALS):
        a = coefficients('Sloanr', law, t, g, m)
        b = coefficients('Sloang', law, t, g, m)
        if not physical(a) or not physical(b):
            continue
        pa, pb = polynomial(a), polynomial(b)
        limits = np.array([positive_integral(pb-r*pa) for r in LAMBDA])
        profiles.append(limits)
    return np.array(profiles)


def system(pairs, k, allowance, data):
    lower, upper = [], []
    for band in ('r', 'g'):
        mag = pairs[band].to_numpy()-baseline(data, band)
        delta = k*pairs['err_'+band].to_numpy()+allowance
        lower.append(1-loss(mag+delta))
        upper.append(1-loss(mag-delta))
    lr, lg = lower
    hr, hg = upper
    f0min, f0max = 1-loss(np.array([.1, -.1]))
    floor = 1-loss(red_anchor(data)-baseline(data, 'r')-.05)
    # Unknowns A_r, B_r, A_g, B_g. Each x = A-B*F must overlap [0,1].
    mat = [[1., -f0max, 0., 0.], [-1., f0min, 0., 0.],
           [0., 0., 1., -f0max], [0., 0., -1., f0min],
           [1., -floor, 0., 0.],
           [1., -hr.min(), 0., 0.], [-1., lr.max(), 0., 0.],
           [0., 0., 1., -hg.min()], [0., 0., -1., lg.max()]]
    rhs = [0., 0., 0., 0., 1., 1., 0., 1., 0.]
    r = np.broadcast_to(LAMBDA, (len(lr), len(LAMBDA)))
    a = np.ones_like(r)
    above = np.stack([-r, r*lr[:, None], a, -hg[:, None]*a], axis=2)
    below = np.stack([r, -r*hr[:, None], -a, lg[:, None]*a], axis=2)
    arr = np.vstack([mat, above.reshape(-1, 4), below.reshape(-1, 4)])
    return arr, np.array(rhs), len(lr)


def feasible(system, upper):
    mat, initial, n = system
    rhs = np.r_[initial, np.tile(upper, n), np.tile(upper+LAMBDA-1., n)]
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', 'Unrecognized options detected', OptimizeWarning)
        test = linprog(np.zeros(4), A_ub=mat, b_ub=rhs,
                       bounds=[(1, None), (0, None)]*2, options={'threads': 1})
    if test.success:
        assert np.max(mat @ test.x-rhs) < 1.e-6
        return True
    if test.status != 2:
        raise ArithmeticError(test.message)
    return False


def insert(data, observed, upper):
    """Known masks on a single photosphere at the observed r depths."""
    rng = np.random.default_rng(3112)
    ref = flux(coefficients('Sloanr', 'quad', 5000, 3.5, 0.))
    blue = flux(coefficients('Sloang', 'quad', 5000, 3.5, 0.))
    x = loss(observed.r.to_numpy()-baseline(data, 'r'))
    simulated = []
    for red in x:
        order = rng.permutation(len(ref))
        simulated.append(np.interp(red, np.cumsum(ref[order]), np.cumsum(blue[order])))
    gray = observed.copy()
    gray['g'] = baseline(data, 'g')+depth(np.array(simulated))
    restrictive = np.maximum(0., 1.-LAMBDA)
    assert feasible(system(gray, 0., 0., data), upper)
    # An exactly uniform fractional coverage lies inside every profile.
    flat = observed.copy()
    flat['g'] = baseline(data, 'g')+depth(x)
    assert feasible(system(flat, 0., 0., data), restrictive)
    cases = [('patchy', gray), ('uniform', flat)]
    for ratio in (1.1, 1.3, 1.5):
        dust = observed.copy()
        dust['g'] = baseline(data, 'g')+ratio*depth(x)
        cases.append((f'dust_{ratio}', dust))
    rows = []
    for name, trial in cases:
        for k, extra in ((0., 0.), (2., .02), (3., .05)):
            passes = feasible(system(trial, k, extra, data), upper)
            rows.append(dict(input=name, errors=k, extra=extra, outer=passes))
    return pd.DataFrame(rows)


def main():
    data = photometry()
    close = pd.read_csv(ROOT/'quick.csv')
    limits = constraints()
    envelope = limits.max(axis=0)
    print('Models', len(limits), 'pairs', len(close), flush=True)
    controls = insert(data, close, envelope)
    controls.to_csv(ROOT/'generated.csv', index=False, float_format=FMT)
    print(controls.to_string(index=False), flush=True)
    rows = []
    for k, extra in product(range(4), (0., .02, .05)):
        problem = system(close, k, extra, data)
        outer = feasible(problem, envelope)
        count = 0 if not outer else sum(feasible(problem, limit) for limit in limits)
        row = dict(errors=k, extra=extra, outer=outer, admitted=count, profiles=len(limits))
        print(row, flush=True)
        rows.append(row)
    pd.DataFrame(rows).to_csv(ROOT/'shared.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
