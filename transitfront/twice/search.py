"""Measure sums of eclipse minima. Run first on early I, then with --validate."""
from pathlib import Path
import io
import sys
import tarfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent / 'scratch/shutter'
SPLIT = 2458000.
GRID = np.linspace(.28, .72, 177)
LIMIT = (1+.03)/(1-.03)
NBOOT = 9999


def stars():
    a = pd.read_csv(SCR / 'ecl.dat', sep=r'\s+', names='id i v p epoch d1 d2'.split(),
                    na_values='-')
    b = pd.read_csv(SCR / 'ident.dat', sep=r'\s+', usecols=[0, 1], header=None,
                    names=['id', 'kind'])
    d = a.merge(b, validate='1:1')
    used = pd.read_csv(ROOT.parent / 'shutter/selection.csv').id
    used2 = d.query("i < 19.5 and p < 3 and d1 >= .15 and d2 >= .10").id
    x = d.query("kind=='NC' and i < 20.5 and d2 >= .20")
    x = x[~x.id.isin(used) & ~x.id.isin(used2)]
    assert len(x) == 2407
    return {r.id: r for r in x.itertuples()}


def load(validate):
    chosen = stars()
    with tarfile.open(SCR / 'phot.tar.gz', 'r|gz') as archive:
        for member in archive:
            parts = member.name.split('/')
            if not member.isfile() or len(parts) != 3:
                continue
            band, name = parts[1], Path(parts[2]).stem
            if band != 'I' and not validate:
                continue
            if name not in chosen or band not in ('I', 'V'):
                continue
            star = chosen[name]
            mag0 = star.i if band == 'I' else star.v
            if not np.isfinite(mag0):
                continue
            data = archive.extractfile(member).read()
            if not validate:
                data = b'\n'.join(line for line in data.splitlines()
                                  if line.strip() and float(line.split()[0]) < SPLIT)
            if not data.strip():
                continue
            t, m, e = np.loadtxt(io.BytesIO(data), ndmin=2).T
            use = (m > 10) & (m < 25) & (e > 0) & (e <= .15)
            f = 10.**(-.4*(m[use] - mag0))
            phase = ((t[use] - star.epoch) / star.p) % 1
            values = np.column_stack([np.floor(t[use]), phase, f])
            if band == 'V':
                yield name, 'V', values
            else:
                yield name, 'early', values[values[:, 0] < SPLIT]
                if validate:
                    yield name, 'late', values[values[:, 0] >= SPLIT]


def nightly(x):
    days, first, n = np.unique(x[:, 0], return_index=True, return_counts=True)
    flux = x[first, 2].copy()
    for i in np.flatnonzero(n > 1):
        flux[i] = np.median(x[x[:, 0] == days[i], 2])
    return np.column_stack([days, flux])


def discovery(x):
    if len(x) < 24:
        return
    y = x[x[:, 1].argsort()]
    lo, hi = [np.searchsorted(y[:, 1], GRID + v, side=s)
              for v, s in [(-.012, 'left'), (.012, 'right')]]
    choices = []
    for j in np.flatnonzero(hi-lo >= 4):
        b = nightly(y[lo[j]:hi[j]])
        if len(b) >= 4:
            choices.append((np.median(b[:, 1]), abs(j-88), GRID[j]))
    return min(choices)[2] if choices else None


def windows(x, phase, blue=False):
    eclipse = .018 if blue else .012
    p = x[:, 1]
    masks = [np.minimum(p, 1-p) <= eclipse, abs(p-phase) <= eclipse]
    for start, span in [(0., phase), (phase, 1-phase)]:
        for offset in (1/3, 2/3):
            masks.append(abs(p-start-span*offset) <= .05*span)
    grouped = [nightly(x[m]) for m in masks]
    required = [1, 1, 2, 2, 2, 2] if blue else [4]*6
    if all(len(y) >= n for y, n in zip(grouped, required)):
        return grouped


def summary(data):
    flux = np.array([np.median(q[:, 1]) for q in data])
    a, b = flux[:2]
    base = min(flux[2:])
    return dict(m1=a, m2=b, q=base, span=max(flux[2:])-base, f0=1-(a+b)/base,
                f3=1-LIMIT*(a+b)/base, qmin=max(0., (base-a-b)/(base+a+b)),
                n1=len(data[0]), n2=len(data[1]), nref=min(map(len, data[2:])))


def process(validate):
    sets = {b: {} for b in ('early', 'late', 'V')}
    choices = {}
    raw = {}
    for key, split, data in load(validate):
        if split == 'early':
            peak = discovery(data)
            if peak is None:
                continue
            choices[key] = peak
        if key in choices:
            used = windows(data, choices[key], split == 'V')
            if used is not None:
                sets[split][key] = summary(used)
                if split == 'late':
                    raw[key] = used
    df = pd.DataFrame([dict(id=k, phase=choices[k], **v) for k, v in sets['early'].items()])
    order = df.sort_values(['f3', 'id'], ascending=[False, True])
    return sets, raw, order


def group_median(data, blocks, counts):
    """Median with integer repetition weights, including even sample sizes."""
    s = data[data[:, 1].argsort()]
    b = np.searchsorted(blocks, s[:, 0].astype(int)//30)
    weights = counts[:, b].cumsum(axis=1)
    n = weights[:, -1]
    low = np.argmax(weights > ((n-1)//2)[:, None], axis=1)
    high = np.argmax(weights > (n//2)[:, None], axis=1)
    return np.where(n > 0, (s[low, 1]+s[high, 1])/2, np.nan)


def bootstrap(raw, seed):
    blocks = np.unique(np.concatenate([g[:, 0].astype(int)//30 for g in raw]))
    k = len(blocks)
    counts = np.random.default_rng(seed).multinomial(k, np.full(k, 1/k), size=NBOOT)
    medians = np.stack([group_median(x, blocks, counts) for x in raw])
    return np.min(medians[2:], axis=0)-LIMIT*(medians[0]+medians[1])


def instability(draws, addition=0., shared=True):
    surplus = draws + addition*(1 if shared else 1-LIMIT)
    return (1 + np.sum(~(surplus > 0)))/(1+len(draws))


def size_cut(z, add, shared, blue=False):
    q = z['q']+add
    f = 1 - (1 if blue else LIMIT)*(z['m1']+z['m2']+(0 if shared else add))/q
    return f, bool(f > 0 and (blue or z['span'] < .10*q))


def evaluate(sets, raw, order):
    checks, recovery = [], []
    selected = set(order.head(12).id)
    for k in order.id:
        a, b, v = [sets[label].get(k) for label in ('early', 'late', 'V')]
        draws = None
        if k in selected:
            rank = np.nan
            if b is not None:
                draws = bootstrap(raw[k], int(k[-5:]))
                rank = instability(draws)
            pass_i = bool(size_cut(a, 0, True)[1] and b and size_cut(b, 0, True)[1]
                          and rank <= .003)
            vpass = bool(v and v['f0'] > 0)
            checks.append(dict(id=k, train=a['f3'], late=b is not None,
                late_f3=b['f3'] if b else np.nan, late_f0=b['f0'] if b else np.nan,
                late_range=b['span']/b['q'] if b else np.nan, failure=rank, i_pass=pass_i,
                v_covered=v is not None, v_f0=v['f0'] if v else np.nan, passed=pass_i and vpass))
        for fraction in (.1, .3, .5):
            for shared in (True, False):
                # The same additive in-band flux at both I epochs.
                add = a['q']*fraction/(1-fraction)
                score, early = size_cut(a, add, shared)
                ahead = ((order.id != k) & (order.f3 >= score)).sum()
                picked = bool(ahead < 12)
                eligible = bool(picked and early and b and size_cut(b, add, shared)[1])
                stable = False
                if eligible:
                    if draws is None:
                        draws = bootstrap(raw[k], int(k[-5:]))
                    stable = instability(draws, add, shared) <= .003
                v_ok = bool(v and size_cut(v, v['q']*fraction/(1-fraction), shared, True)[1])
                recovery.append(dict(fraction=fraction, shared=shared, late=b is not None,
                                     both=b is not None and v is not None, picked=picked,
                                     eligible=eligible, stable=stable, recovered=stable and v_ok))
    tally = pd.DataFrame(recovery).groupby(['fraction', 'shared']).agg(
        n=('late', 'size'), late=('late', 'sum'), both=('both', 'sum'), selected=('picked', 'sum'),
        eligible=('eligible', 'sum'), stable=('stable', 'sum'), recovered=('recovered', 'sum'))
    return pd.DataFrame(checks), tally.reset_index()


def main(validate=False):
    sets, raw, order = process(validate)
    print(len(order), 'usable,', (order.f0 > 0).sum(), 'positive', (order.f3 > 0).sum(), 'with margin')
    print(order.head(12).to_string(index=False), flush=True)
    path = ROOT/'predictions.csv'
    snapshot = order.head(12).to_csv(index=False, float_format='%.10g')
    if not validate:
        path.write_text(snapshot)
        order.to_csv(ROOT/'early.csv', index=False, float_format='%.10g')
        return
    assert path.read_text() == snapshot
    checks, recovery = evaluate(sets, raw, order)
    for name, result in [('checks', checks), ('recovery', recovery)]:
        print(result.to_string(index=False))
        result.to_csv(ROOT/f'{name}.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    main('--validate' in sys.argv)
