"""Measure fixed predictions first in later I, then V with --color."""
import sys

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from model import ROOT, FMT, load, orthogonal, project


def design(data, r, lag=None):
    return data.design(r.phase, r.w1, r.w2, r.lag if lag is None else lag)


def score_rank(t, values, seed, count=19999):
    index = np.unique(np.floor(t/30), return_inverse=True)[1]
    blocks = np.bincount(index, weights=values)
    rng = np.random.default_rng(seed)
    signs = rng.integers(2, size=(count, len(blocks)), dtype=np.int8)*2-1
    null = signs @ blocks
    return (1 + np.sum(null >= blocks.sum()-1.e-10))/(1+count)


def later(data, r, addition=0.):
    out = dict(id=r.id, covered=False, i_pass=False)
    if data is None or data.df <= 4:
        return out
    x, n = design(data, r)
    out.update(dict(zip(['n1', 'n2', 'ne1', 'ne2'], n)))
    gram = x.T @ x
    if n.min() < 4 or np.linalg.cond(gram) >= 1e9:
        return out
    y = data.y+addition
    estimate = np.linalg.solve(gram, x.T @ y)
    e = y-x @ estimate
    scatter = max(1., np.sqrt((e @ e)/(data.df-4)))
    se = scatter*np.sqrt(np.diag(np.linalg.inv(gram)))
    q = orthogonal(x[:, :2])
    trial = project(x[:, 2:] @ np.array([r.e1, r.e2]), q)
    prod = trial*project(y, q)
    coefficient = prod.sum()/(trial @ trial)
    rank = score_rank(data.t, prod, int(r.id[-5:]))
    direct = np.array([r.d1, r.d2])
    stable = np.all(abs(estimate[:2]-direct) <= np.maximum(.2*direct, 3*se[:2]))
    shape = np.all(abs(estimate[2:]-[r.e1, r.e2]) <= 3*se[2:])
    strong = np.all(estimate[2:] >= 1.5*se[2:])
    passed = stable and shape and strong and .4 <= coefficient <= 1.6 and rank <= .005
    out.update(covered=True, d1=estimate[0], d2=estimate[1], e1=estimate[2], e2=estimate[3],
               se1=se[2], se2=se[3], coefficient=coefficient, stable=stable, shape=shape,
               strong=strong, rank=rank, i_pass=bool(passed))
    return out


def coupled(x, r, opposite):
    if opposite:
        return x[:, :2]+x[:, [3, 2]]*[r.e2/r.d1, r.e1/r.d2]
    return x[:, :2]+x[:, 2:]*[r.e1/r.d1, r.e2/r.d2]


def color(data, r, addition=0.):
    out = dict(id=r.id, covered=False, v_pass=False)
    if data is None or data.df <= 4:
        return out
    x, n = design(data, r)
    out.update(dict(zip(['n1', 'n2', 'ne1', 'ne2'], n)))
    if n.min() < 2 or np.linalg.cond(x.T @ x) >= 1e9:
        return out
    y = data.y+addition
    cross = coupled(x, r, True)
    same = coupled(x, r, False)
    d, a = nnls(cross, y)
    q = nnls(x[:, :2], y)[1]
    b = nnls(same, y)[1]
    scale = max(1., a*a/(data.df-2))
    vs_zero, vs_same = (q*q-a*a)/scale, (b*b-a*a)/scale
    passed = d.min() > 0 and vs_zero >= 9 and vs_same >= 4
    out.update(covered=True, d1=d[0], d2=d[1], predicted1=r.e1*d[1]/r.d2,
               predicted2=r.e2*d[0]/r.d1, vs_zero=vs_zero, vs_same=vs_same, v_pass=bool(passed))
    return out


def main(blue=False):
    selected = pd.read_csv(ROOT/'predictions.csv')
    if blue:
        assert (ROOT/'later.csv').exists()
    data = dict(load('V' if blue else 'late', set(selected.id)))
    fn = color if blue else later
    result = pd.DataFrame([fn(data.get(r.id), r) for r in selected.itertuples()])
    if blue:
        test = pd.read_csv(ROOT/'later.csv')
        result = result.merge(test[['id', 'i_pass']], validate='1:1')
        result['overall'] = result.v_pass & result.i_pass
    print(result.round(5).to_string(index=False))
    result.to_csv(ROOT/('color.csv' if blue else 'later.csv'), index=False, float_format=FMT)


if __name__ == '__main__':
    main('--color' in sys.argv)
