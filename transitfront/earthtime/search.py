"""Fit an annual timing displacement to each eclipse. Run first without --validate."""
from functools import lru_cache
import io
from pathlib import Path
import sys
import tarfile

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.interpolate import BSpline

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent / 'scratch/shutter'
SPLIT = 2458000.
EDGE = .17
KNOTS = np.r_[np.repeat(-EDGE, 3), np.linspace(-EDGE, EDGE, 9), np.repeat(EDGE, 3)]
SPLINE = BSpline(KNOTS, np.eye(len(KNOTS)-4), 3)
DERIV = SPLINE.derivative()
CENTERS = SPLINE(np.array([-.12, 0., .12]))


def sample():
    cat = pd.read_csv(SCR / 'ecl.dat', sep=r'\s+', names='id i v p epoch d1 d2'.split(),
                      na_values='-')
    ids = pd.read_csv(SCR / 'ident.dat', sep=r'\s+', header=None, usecols=[0, 1, 2, 3],
                      names=['id', 'kind', 'ra', 'dec'])
    exclude = pd.read_csv(ROOT.parent / 'shutter/selection.csv').id
    merged = cat.merge(ids, validate='1:1')
    sel = merged[~merged.id.isin(exclude)].query(
        "i < 19.5 and p < 3 and d1 >= .15 and d2 >= .10 and kind in ['C', 'NC']")
    assert len(sel) == 3189
    return {r.id: r for r in sel.itertuples()}


@lru_cache(maxsize=1)
def position():
    grid = np.arange(2453000., 2462000.)
    t = Time(grid, format='jd', scale='tdb')
    radius = get_body_barycentric('earth', t) - get_body_barycentric('sun', t)
    return grid, radius.xyz.to_value('au')*(499.00478384/86400.)


def projection(t, row):
    def degrees(s):
        a, b, c = map(float, s.split(':'))
        return np.sign(a) * (abs(a) + b/60 + c/3600) if a != 0 else b/60 + c/3600
    ra = np.deg2rad(15*degrees(row.ra))
    dec = np.deg2rad(degrees(row.dec))
    unit = np.array([np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec), np.sin(dec)])
    grid, xyz = position()
    assert t.min() >= min(grid[0], grid[-1]) and t.max() <= grid[-1]
    return np.array([np.interp(t, grid, coord) for coord in xyz]).T @ unit


def load(validate):
    stars = sample()
    with tarfile.open(SCR / 'phot.tar.gz', 'r|gz') as archive:
        for member in archive:
            if not member.isfile() or not member.name.startswith('phot/I/'):
                continue
            key = Path(member.name).stem
            if key not in stars or not member.size:
                continue
            r = stars[key]
            data = archive.extractfile(member).read()
            if not validate:
                data = b'\n'.join(line for line in data.splitlines()
                                  if line.strip() and float(line.split()[0]) < SPLIT)
            if not data.strip():
                continue
            t, m, e = np.loadtxt(io.BytesIO(data), ndmin=2).T
            use = (m > 10) & (m < 25) & (e > 0) & (e <= .10)
            if use.sum() < 150:
                continue
            t, m, e = t[use], m[use], np.maximum(e[use], .005)
            delay = projection(t, r)
            phase = ((t-r.epoch) / r.p) % 1
            halves = []
            for late in range(1+validate):
                parts = []
                for p in ((phase+.5) % 1 - .5, phase-.5):
                    w = ((t >= SPLIT) == late) & (abs(p) <= EDGE)
                    parts.append((t[w], m[w], e[w], p[w], delay[w]/r.p))
                halves.append(parts)
            yield r, halves


def weighted(x, y, w):
    # Return coefficients and the linear map from observations to coefficients.
    root_w = np.sqrt(w)
    scale = np.linalg.norm(root_w[:, None] * x, axis=0)
    if np.min(scale) <= 0:
        return None, None
    a = root_w[:, None] * x / scale
    u, s, v = np.linalg.svd(a, full_matrices=False)
    if s[-1] < s[0] * 1e-8:
        return None, None
    operator = ((v.T/s) @ u.T) * root_w[None, :] / scale[:, None]
    return operator @ y, operator


def fit(part, inject=False):
    t, y, e, p, q = part
    if len(t) < 75:
        return
    _, groups = np.unique((t // 60).astype(int), return_inverse=True)
    n = max(groups) + 1
    if n < 12:
        return
    phase = p+q if inject else p
    dt = (t-t.mean()) / 365.25
    a = 2*np.pi*dt
    design = np.column_stack([SPLINE(phase), dt, np.sin(a), np.cos(a)])
    w = 1/e**2
    b, _ = weighted(design, y, w)
    if b is None:
        return
    residual = (y-design @ b)/e
    sd = max(1., 1.4826*np.median(abs(residual-np.median(residual))))
    w *= np.minimum(1., 3*sd/np.maximum(abs(residual), 1e-10))
    b, _ = weighted(design, y, w)
    if b is None:
        return
    knots = b[:CENTERS.shape[1]]
    l, mid, r = CENTERS @ knots
    if mid-max(l, r) < .06:
        return
    slope = DERIV(phase) @ knots
    final = np.column_stack([design, dt*slope, dt**2*slope, -q*slope])
    c, op = weighted(final, y, w)
    if c is None:
        return
    # Hold the measured derivative and final robust weights fixed for these errors.
    effect = op[-1]
    cluster = np.bincount(groups, weights=effect*(y-final @ c))
    err = max(np.linalg.norm(e*effect), np.linalg.norm(cluster)*np.sqrt(n/(n-1)))
    if err <= 0:
        return
    return c[-1], err, len(t), n


def combine(x, y):
    if x is None or y is None:
        return
    a, ea, n1, k1 = x
    b, eb, n2, k2 = y
    score = min(a/ea, (a-b)/np.hypot(ea, eb))
    good = abs(a-1) <= .5 and abs(b) <= .5 and a-b >= .5
    return dict(primary=a, err1=ea, n1=n1, groups1=k1, secondary=b, err2=eb, n2=n2,
                groups2=k2, score=score, good=good, passed=good and score >= 3.5)


def rank(rows):
    df = pd.DataFrame(rows)
    order = df[df.good].sort_values(['score', 'id'], ascending=[False, True])
    return df, order


def run(validate):
    rows = []
    measurements = {}
    for r, halves in load(validate):
        pair = [fit(part) for part in halves[0]]
        choice = combine(*pair)
        if choice is not None:
            rows.append(dict(id=r.id, kind=r.kind, **choice))
            if validate:
                measurements[r.id] = (pair, halves)
    df, order = rank(rows)
    print('Usable, eligible, median estimated uncertainties:', len(df), len(order),
          df[['err1', 'err2']].median().to_dict(), flush=True)
    print(order.head(8).to_string(index=False), flush=True)
    path = ROOT/'predictions.csv'
    snapshot = order.head(8).to_csv(index=False, float_format='%.10g')
    if not validate:
        path.write_text(snapshot)
        df.to_csv(ROOT/'early.csv', index=False, float_format='%.10g')
        return
    assert path.read_text() == snapshot
    validation, calibration = [], []
    for key, (pair, halves) in measurements.items():
        late = [fit(part) for part in halves[1]]
        response = combine(*late)
        if key in set(order.head(8).id):
            validation.append(dict(id=key, covered=response is not None, **(response or {})))
        simulated = [[fit(part, True) for part in parts] for parts in halves]
        for both in (False, True):
            training = combine(simulated[0][0], simulated[0][1] if both else pair[1])
            test = combine(simulated[1][0], simulated[1][1] if both else late[1])
            picked = False
            if training and training['good']:
                ahead = ((order.id != key) & (order.score >= training['score'])).sum()
                picked = ahead < 8
            calibration.append(dict(both=both, selected=picked, covered=test is not None,
                                    recovered=bool(picked and test and test['passed'])))
    checks = pd.DataFrame(validation)
    recovery = pd.DataFrame(calibration).groupby('both').agg(
        n=('covered', 'size'), covered=('covered', 'sum'), picked=('selected', 'sum'),
        recovered=('recovered', 'sum')).reset_index()
    for name, result in [('checks', checks), ('recovery', recovery)]:
        print(result.to_string(index=False))
        result.to_csv(ROOT / f'{name}.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    run('--validate' in sys.argv)
