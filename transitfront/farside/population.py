"""Paired simulated catalogs with only direct eclipses and the real observing schedules."""
from types import SimpleNamespace
import numpy as np
import pandas as pd
from model import ROOT, FMT, Trials, distance, load, project
from validate import later

N = 256
COLS = ['lag', 'score', 'd1', 'd2', 'e1', 'e2']
BASES = ['gaussian', 'disk']
IMPACT, SCALE, OFFSET = [x.ravel() for x in np.meshgrid(
    [0., .5, .75], np.arange(1.5, 3.6, .5), np.arange(-.5, .51, .25), indexing='ij')]


def blocked_fraction(d, k):
    """Intersection of circles with radii 1 and k, divided by pi."""
    value = np.zeros_like(d)
    value[d <= abs(k-1)] = min(1., k*k)
    partial = (d > abs(k-1)) & (d < k+1)
    x = d[partial]
    a = np.arccos(np.clip((x*x+1-k*k)/(2*x), -1, 1))
    b = np.arccos(np.clip((x*x+k*k-1)/(2*k*x), -1, 1))
    s = np.sqrt(np.maximum(0., ((1+k)**2-x*x)*(x*x-(1-k)**2)))
    value[partial] = (a+k*k*b-.5*s)/np.pi
    return value


def shape(data, center, width, ratio):
    z = distance(data.p[:, None]-(center+OFFSET*width))/(width*SCALE)
    d = (1+ratio)*np.sqrt(IMPACT**2+(1-IMPACT**2)*z*z)
    return project(data.w[:, None]*blocked_fraction(d, ratio), data.q)


def simplex(x1, x2, y):
    """Maximize improvement over two positive light fractions with sum <= 1."""
    a = (x1*x1).sum(axis=0)[:, None]
    b = (x2*x2).sum(axis=0)
    c = x1.T @ x2
    u, v = (y @ x1)[:, None], y @ x2
    det = a*b-c*c
    interior = det > 1.e-10*a*b
    det = np.where(interior, det, 1.)
    p, q = (u*b-v*c)/det, (v*a-u*c)/det
    inside = interior & (p >= 0) & (q >= 0) & (p+q <= 1)
    benefit = np.where(inside, p*u+q*v, -np.inf)
    # Include the boundaries with either coefficient zero and their sum one.
    aa = np.clip(u/np.maximum(a, 1.e-15), 0., 1.)
    bb = np.clip(v/np.maximum(b, 1.e-15), 0., 1.)
    z = np.clip((u-v+b-c)/np.maximum(a+b-2*c, 1.e-15), 0., 1.)
    for f, g in [(aa, 0.), (0., bb), (z, 1-z)]:
        improve = 2*(f*u+g*v)-(f*f*a+g*g*b+2*c*f*g)
        choose = improve > benefit
        benefit = np.where(choose, improve, benefit)
        p, q = np.where(choose, f, p), np.where(choose, g, q)
    return benefit, p, q


def fit(data, r):
    separated = distance(r.phase+OFFSET*r.w2-OFFSET[:, None]*r.w1)
    keep = separated > SCALE[:, None]*r.w1+SCALE*r.w2
    answer = None
    for ratio in [.5, .75, 1., 4/3, 2.]:
        a = shape(data, 0., r.w1, ratio)
        b = shape(data, r.phase, r.w2, 1/ratio)
        benefit, p, q = simplex(a, b, data.y)
        benefit[~keep] = -np.inf
        i, j = np.unravel_index(np.argmax(benefit), benefit.shape)
        if answer is None or answer.gain < benefit[i, j]:
            answer = SimpleNamespace(id=r.id, ratio=ratio, i=i, j=j, light1=p[i, j],
                                     light2=q[i, j], gain=benefit[i, j])
    assert np.isfinite(answer.gain)
    return answer


def populations(data, r, physical, late=False):
    first = shape(data, 0., r.w1, physical.ratio)[:, physical.i]
    second = shape(data, r.phase, r.w2, 1/physical.ratio)[:, physical.j]
    disk = physical.light1*first+physical.light2*second
    gx, _ = data.templates([0., r.phase], [r.w1, r.w2])
    gaussian = gx @ [r.primary, r.secondary]
    groups = np.unique(np.floor(data.t/30), return_inverse=True)[1]
    seed = int(r.id[-5:])+(400000 if late else 300000)
    rng = np.random.default_rng(seed)
    signs = 2*rng.integers(2, size=(groups.max()+1, N), dtype=np.int8)-1
    noise = project((data.y-disk)[:, None]*signs[groups], data.q)
    return [noise+signal[:, None] for signal in [gaussian, disk]]


def select(grid, y):
    """The same search as Trials.choose, for whole columns of mock data."""
    num = len(grid.lag)
    flat = grid.x.transpose(0, 2, 1).reshape(num*4, len(y))
    prod = (flat @ y).reshape(num, 4, -1)
    depth = grid.inv @ prod
    v = np.maximum(1., ((y*y).sum(axis=0)-(depth*prod).sum(axis=1))/(grid.df-4))
    se = np.sqrt(np.diagonal(grid.inv, axis1=1, axis2=2)[:, :, None]*v[:, None, :])
    a, b, e, f = depth.transpose(1, 0, 2)
    ok = (a > b) & (b > .02) & (e > 0) & (f > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        k = np.sqrt(e*f/(a*b))
        area = np.sqrt(e*a/(f*b))
        bright = np.sqrt(f*a/(e*b))
    ok &= (area >= .5) & (area <= 2.) & (bright >= 1.15) & (k >= .02) & (k <= .75)
    score = np.minimum(e/se[:, 2, :], f/se[:, 3, :])
    # A circular equal-width binary can give the same templates in reverse
    # order half a cycle later. Resolve numerical ties deterministically.
    best = np.max(np.where(ok, score, -np.inf), axis=0)
    j = np.argmax(ok & (score >= best-1e-10), axis=0)
    col = np.arange(y.shape[1])
    out = np.column_stack([grid.lag[j], score[j, col], depth[j, :, col]])
    out[~ok.any(axis=0)] = np.nan
    check = grid.choose(y[:, 0]-grid.y)
    if check:
        assert abs(out[0, 1]-check['score']) < 1e-8
        if abs(out[0, 0]-check['lag']) < 1e-10:
            np.testing.assert_allclose(out[0], [check[key] for key in COLS], atol=1e-8)
    else:
        assert np.isnan(out[0, 1])
    return out


def train(catalog):
    names = sorted(catalog)
    params = {}
    records = np.full((2, len(names), N, len(COLS)), np.nan)
    for count, (name, data) in enumerate(load('early', catalog)):
        if count % 50 == 0:
            print('Early', count, name, flush=True)
        index = names.index(name)
        r = catalog[name]
        grid = Trials(data, r.phase, r.w1, r.w2)
        assert len(grid.lag) == r.trials
        physical = params[name] = fit(data, r)
        for k, y in enumerate(populations(data, r, physical)):
            records[k, index] = select(grid, y)
    assert len(params) == len(names)
    jobs = {}
    for k in range(2):
        score = records[k, :, :, 1]
        top = np.argsort(-score, axis=0, kind='stable')[:8]
        for j in range(N):
            for i in top[:, j]:
                assert np.isfinite(score[i, j])
                jobs.setdefault(names[i], []).append((k, j, records[k, i, j]))
    return params, jobs


def test(catalog, params, jobs):
    results = []
    late = dict(load('late', jobs))
    for ix, (name, assignments) in enumerate(sorted(jobs.items())):
        if ix % 50 == 0:
            print('Late', ix, name, flush=True)
        row = catalog[name]
        data = late.get(name)
        if data:
            y = populations(data, row, params[name], True)
        for k, j, values in assignments:
            r = SimpleNamespace(id=name, phase=row.phase, w1=row.w1, w2=row.w2,
                                **dict(zip(COLS, values)))
            res = later(data, r, y[k][:, j]-data.y if data else 0.)
            results.append(dict(id=name, model=BASES[k], draw=j, score=r.score,
                                covered=res['covered'], i_pass=res['i_pass']))
    return pd.DataFrame(results)


def main():
    dataset = pd.read_csv(ROOT/'early.csv').query('trials > 0')
    catalog = {r.id: r for r in dataset.itertuples()}
    params, jobs = train(catalog)
    shapes = pd.DataFrame([vars(p) for p in params.values()])
    shapes.to_csv(ROOT/'uniform.csv', index=False, float_format=FMT)
    data = test(catalog, params, jobs)
    assert len(data) == 2*8*N
    draws = data.groupby(['model', 'draw']).agg(covered=('covered', 'sum'),
                                count=('i_pass', 'sum'), best=('score', 'max'))
    draws.to_csv(ROOT/'null_draws.csv', float_format=FMT)
    repeat = data.groupby(['id', 'model']).agg(selected=('covered', 'size'),
                                covered=('covered', 'sum'), count=('i_pass', 'sum'))
    repeat.to_csv(ROOT/'null_stars.csv')
    print(draws.reset_index().groupby('model')['count'].agg(['sum', 'mean', 'max']))
    print(draws.reset_index().groupby('model')['count'].value_counts())
    print(repeat.sort_values('count', ascending=False).head(10))


if __name__ == '__main__':
    main()
