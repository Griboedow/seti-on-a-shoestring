"""Run without arguments for training, then --validate for the frozen forecasts."""
from functools import lru_cache
from itertools import combinations
import sys

import numpy as np
import pandas as pd

from source import ROOT, tables

SPLIT = 790.
PATTERN = np.array([1., -1, -1, 1, -1, 1, 1, -1])
WORDS = np.stack([np.roll(PATTERN, j) for j in range(8)])
LIMIT = .005


def score(x):
    norm = np.linalg.norm(x, axis=-1)
    return x.sum(axis=-1) / np.where(norm == 0, 1., norm)


@lru_cache(maxsize=12)
def masks(n):
    if n <= 16:
        return 2. * ((np.arange(2**n)[:, None] >> np.arange(n)) % 2) - 1.
    rng = np.random.default_rng(43052 + n)
    return rng.choice([-1., 1.], (19999, n))


def rank(x):
    # Sign reversals leave the normalization unchanged.
    extra = int(len(x) > 16)
    null = masks(len(x)) @ x
    return (extra + np.sum(null >= x.sum() - 1e-10)) / (extra + len(null))


def report(family, component, v, unit):
    for i, half in enumerate(('early', 'late')):
        x = v[i]
        row = dict(family=family, component=component, half=half, unit=unit,
                   blocks=len(x), median=np.median(x), mean=np.mean(x), score=score(x))
        if i:
            row.update(rank=rank(x), paired_rank=rank(np.add.reduceat(x, np.arange(0, len(x), 2))))
        summary.append(row)


def peaks(half):
    x = pd.read_csv(ROOT.parent / 'glint' / f'{half}_sectors.csv')
    x['deg'] = np.rint(360 * x.phase).astype(int)
    a, b = [x.pivot(index='deg', columns='sector', values=y)
            for y in ['PDCSAP_FLUX', 'SAP_FLUX']]
    deg = sorted(k for k in a.index if 0 < k < 180 and 360 - k in a.index)
    out = {}
    for k in deg:
        p = a.loc[[k, 360-k]].to_numpy()
        ok = np.isfinite(p).all(axis=0)
        if ok.sum() >= 8:
            out[k] = (p[:, ok], b.loc[[k, 360-k]].to_numpy()[:, ok])
    return out


def equal(x):
    lo, hi = sorted(np.median(x, axis=1))
    return lo > 0 and hi <= 2 * lo


def peak_pass(x, y):
    return equal(x) and np.all(np.median(y, axis=1) > 0) and max(map(rank, x)) <= LIMIT


def kepler_blocks(df, field, validate):
    length = 4 if field == 'depth' else 8
    fit = (df.out == 0) & (df.over == 0) & (df['e_' + field] > 0)
    if field == 'depth':
        fit &= (df.depth.abs() < 1.) & (df.e_depth < 1.)
    stats = {}
    for k, g in df.assign(keep=fit).groupby('koi'):
        n = g.n.to_numpy()
        indices = n // length
        late = g.day.to_numpy() >= SPLIT
        ok = g.keep.to_numpy(copy=True)
        both = np.intersect1d(indices[~late], indices[late])
        ok &= ~np.isin(indices, both)
        scale = np.median(g['e_' + field].to_numpy()[ok & ~late]) if (ok & ~late).any() else 0
        blocks = []
        for test in (False, True):
            use = ok & (late == test)
            ii, inv, counts = np.unique(indices[use], return_inverse=True, return_counts=True)
            take = counts >= (3 if length == 4 else 8)
            if take.sum() < 9:
                break
            if not test or validate:
                a = np.full((len(ii), length), np.nan)
                a[inv, n[use] % length] = g[field].to_numpy()[use]
                blocks.append(a[take])
        else:
            stats[k] = (scale, blocks)
    return stats


def parity(y):
    design = np.array([np.ones(4), np.arange(4), (-1.)**np.arange(4)]).T
    # Group blocks by their missing slot, using 4 for complete blocks.
    groups = np.where(np.isnan(y).any(axis=1), np.isnan(y).argmax(axis=1), 4)
    v = np.empty(len(y))
    for j in np.unique(groups):
        keep = np.arange(4) != j
        v[groups == j] = y[groups == j][:, keep] @ np.linalg.pinv(design[keep])[2]
    return v


def timing_projection():
    t = np.arange(8)
    basis = [np.column_stack([np.cos(t*h*np.pi/4), np.sin(t*h*np.pi/4)]) for h in (1, 3)]
    design = np.column_stack([np.ones(8), t, *basis])
    inverse = np.linalg.pinv(design)
    proj = []
    for i, b in enumerate(basis):
        c = WORDS @ b / 4.
        proj.append((c / np.sum(c*c, axis=1, keepdims=True)) @ inverse[2+2*i:4+2*i])
    p = np.stack(proj, axis=1)
    assert np.allclose(np.einsum('shi,si->sh', p, WORDS), 1)
    assert np.allclose(p[:, 0] @ basis[1], 0) and np.allclose(p[:, 1] @ basis[0], 0)
    return p


PROJ = timing_projection()


def timing(y):
    return PROJ @ y.T


def choose(data, parity_data, times, meta):
    p = [(min(score(x)), k) for k, (x, _) in data.items() if equal(x)]
    pair = []
    for kic, g in meta.loc[list(parity_data)].groupby('kepid'):
        for i, j in combinations(sorted(g.index), 2):
            z, w = [score(parity_data[k][1][0]) for k in (i, j)]
            pair.append((min(abs(z), abs(w)), (i, j, int(np.sign(z)), int(np.sign(w)))))
    t = [(s, (k, j)) for k, (_, a) in times.items()
         for j, s in enumerate(score(a[0]).min(axis=1))]
    forecasts = []
    for name, entries in zip(['mirror', 'depth', 'timing'], [p, pair, t]):
        if not entries:
            raise ValueError(f'No eligible early prediction for {name}')
        best, choice = min(entries, key=lambda row: (-row[0], row[1]))
        forecasts.append(dict(test=name, trials=len(entries), winner=choice, early_min=best))
    return forecasts, pair


def validate(forecasts, pair, a, b, d, t):
    injections = []

    def result(family, amp, draws):
        trials = np.asarray(list(draws))
        injections.append(dict(test=family, added=amp, trials=len(trials),
                               selected=trials[:, 0].sum(), recovered=trials[:, 1].sum()))

    def inject_peak(amp):
        for k in sorted(a.keys() & b.keys()):
            x, y = a[k][0] + amp, b[k][0] + amp
            selected = equal(x) and min(score(x)) > forecasts[0]['early_min']
            yield selected, selected and peak_pass(y, b[k][1] + amp)

    j = forecasts[0]['winner']
    for i, deg in enumerate([j, 360-j]):
        report('mirror', deg, [a[j][0][i], b[j][0][i]], 'ppm')
        summary[-1]['sap_median'] = np.median(b[j][1][i])
    print('Mirror pass:', peak_pass(*b[j]), 'late coverage:', len(b))
    for amp in (10, 30):
        result('mirror', amp, inject_peak(amp))

    def inject_depth(amp):
        for _, (i, j, _, _) in pair:
            # Even events deeper on the lower KOI, shallower on the higher KOI.
            case = [[x * s + amp*d[k][0] for x in d[k][1]] for k, s in [(i, 1), (j, -1)]]
            selected = min(score(x[0]) for x in case) > forecasts[1]['early_min']
            yield selected, selected and max(rank(x[1]) for x in case) <= LIMIT

    i, j, s, u = forecasts[1]['winner']
    for k, sign in ((i, s), (j, u)):
        report('depth', k, [x*sign for x in d[k][1]], 'fraction')
    for amp in (.5, 1.):
        result('depth', amp, inject_depth(amp))

    def inject_time(amp, control=False):
        word = WORDS[0]
        if control:
            # A pure sinusoid with the same RMS and fundamental phase as the pattern.
            e = np.exp(2j*np.pi*np.arange(8)/8)
            sine = (e * (e.conj() @ word)).real
            word = sine / sine.std()
        for scale, halves in t.values():
            delta = amp * scale * (PROJ @ word)[:, :, None]
            train = score(halves[0] + delta).min(axis=1)
            picked = np.argmax(train)
            selected = train[picked] > forecasts[2]['early_min'] and (control or picked == 0)
            yield selected, selected and max(map(rank, (halves[1] + delta)[picked])) <= LIMIT

    k, shift = forecasts[2]['winner']
    for i, label in enumerate(['fundamental', 'third harmonic']):
        report('timing', label, [x[shift, i] for x in t[k][1]], 'minutes')
    for amp in (.5, 1.):
        result('timing', amp, inject_time(amp))
    result('single sine', 1., inject_time(1., True))
    for name, rows in [('checks', summary), ('recovery', injections)]:
        df = pd.DataFrame(rows)
        print(df.to_string(index=False))
        df.to_csv(ROOT / f'{name}.csv', index=False, float_format='%.10g')


def main(test):
    meta, df = tables()
    a = peaks('early')
    d = {k: (s, [parity(y) for y in h])
         for k, (s, h) in kepler_blocks(df, 'depth', test).items()}
    t = {k: (s, [timing(y) for y in h])
         for k, (s, h) in kepler_blocks(df, 'oc', test).items()}
    forecasts, pair = choose(a, d, t, meta)
    print('Early phase pairs with coverage:', len(a), 'eligible depth planets:', len(d),
          'depth stars with pairs:', len(set(meta.at[i, 'kepid'] for _, (i, *_rest) in pair)),
          'timing planets:', len(t))
    print(forecasts)
    s = pd.DataFrame(forecasts).to_csv(index=False, float_format='%.10g')
    output = ROOT / 'predictions.csv'
    if not test:
        output.write_text(s)
        return
    assert output.read_text() == s
    print(meta.loc[list(forecasts[1]['winner'][:2]) + [forecasts[2]['winner'][0]],
                   ['kepler_name', 'kepid', 'period']])
    validate(forecasts, pair, a, peaks('late'), d, t)


summary = []
if __name__ == '__main__':
    main('--validate' in sys.argv)
