"""OGLE shutter selections. Run, freeze predictions.csv, then run with --validate."""
from pathlib import Path
import io
import sys
import tarfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent / 'scratch/shutter'
EPOCH = 2458000


def load(validate):
    stars = {r.id: r for r in pd.read_csv(ROOT / 'selection.csv').itertuples()}
    with tarfile.open(SCR / 'phot.tar.gz', 'r|gz') as archive:
        for member in archive:
            parts = member.name.split('/')
            if not member.isfile() or len(parts) != 3:
                continue
            band, name = parts[1], Path(parts[2]).stem
            if band != 'I' and not validate:
                continue
            if name not in stars or band not in ('I', 'V'):
                continue
            star = stars[name]
            mag0 = star.i if band == 'I' else star.v
            if not np.isfinite(mag0):
                continue
            data = archive.extractfile(member).read()
            if not validate:
                # Read only the date for reserve photometry.
                data = b'\n'.join(row for row in data.splitlines()
                                  if row.strip() and int(float(row.split()[0])) % 2)
            if not data.strip():
                continue
            t, m, e = np.loadtxt(io.BytesIO(data), ndmin=2).T
            use = (m > 10) & (m < 25) & (e > 0) & (e <= .10)
            f = 10.**(-.4*(m[use] - mag0))
            nights = np.floor(t[use]).astype(int)
            phase = ((t[use] - star.epoch) / star.p + .5) % 1 - .5
            values = np.column_stack([nights, phase, f, .4*np.log(10)*e[use]*f])
            if band == 'V':
                yield name, 'V', values
            else:
                yield name, 'train', values[nights % 2 == 1]
                if validate:
                    yield name, 'reserve', values[nights % 2 == 0]


def aggregate(x):
    """Night medians get one vote even with several observations per night."""
    n = len(x)
    if n == 0:
        return np.nan, np.nan, 0
    night, _, flux, sigma = x.T
    nights, first, counts = np.unique(night, return_index=True, return_counts=True)
    f = flux[first].copy()
    s = sigma[first].copy()
    for i in np.flatnonzero(counts > 1):
        m = night == nights[i]
        f[i] = np.median(flux[m])
        s[i] = np.median(sigma[m])
    med = np.median(f)
    err = max(1.4826 * np.median(abs(f - med)), np.median(s))
    return med, 1.253*err / np.sqrt(len(f)), len(f)


def measure(x, band):
    if x is None:
        return
    p = x[:, 1]
    center = abs(p) <= .02
    side = (abs(p) >= .18) & (abs(p) <= .32)
    rows = []
    for late in [False, True]:
        m = (x[:, 0] >= EPOCH) == late
        c, l, r = [aggregate(x[m & w]) for w in [center, side & (p < 0), side & (p > 0)]]
        if min(l[2], r[2]) < (2 if band == 'V' else 6):
            return
        if c[2] < (int(not late) if band == 'V' else 3):
            return
        rows.append((c, l, r))
    return np.array(rows)


def metrics(y):
    f, e, n = y.transpose(2, 0, 1)
    first, last = f
    depth = first[1:].mean() - first[0]
    change = first - last
    d = change[1:].mean()
    e_d = np.linalg.norm(e[:, 1:]) / 2
    e_m = np.linalg.norm(e[:, 0])
    h = d/depth if depth > 0 else np.nan
    score = (d - abs(change[0])) / np.hypot(e_d, e_m)
    eligible = bool(depth >= .25 and 0 < h < 1 and min(change[1:]) > 0)
    return dict(depth=depth, d=d, e_d=e_d, h=h, mid=change[0], e_mid=e_m,
                n_mid0=int(n[0, 0]), n_mid1=int(n[1, 0]), left=change[1], right=change[2],
                score=score, eligible=eligible,
                good=bool(d >= .02 and d >= 3*e_d and abs(change[0]) <= .35*d
                          and min(change[1:]) > 0))


def test(pred, reserve, v):
    h = pred['h']
    r = metrics(reserve) if reserve is not None else {}
    blue = metrics(v) if v is not None else {}
    before = blue.get('depth', np.nan)
    expected = before*h
    ok_i = bool(pred['good'] and r.get('good') and abs(r['h'] - h) <= .35*h)
    ok_v = bool(before > 0 and expected > 0 and blue['d'] >= 2*blue['e_d']
                and abs(blue['d'] - expected) <= .35*expected)
    return dict(initial=pred['good'], reserved=reserve is not None, v_covered=v is not None,
                v_expected=expected, v_loss=blue.get('d', np.nan), v_error=blue.get('e_d', np.nan),
                h_reserved=r.get('h', np.nan), i_pass=ok_i, v_pass=ok_v,
                joint=ok_i and ok_v)


def inject(y, h, uniform):
    if y is None:
        return
    z = y.copy()
    f = y[0, :, 0]
    q = np.mean(f[1:])
    loss = h * (q - f[0])
    z[1, :, 0] -= loss * (f/q if uniform else np.array([0., 1., 1.]))
    return z


def sensitivity(sets, observed):
    tally = []
    for uniform in (False, True):
        for h in (.1, .25):
            rows = []
            for name, a in sets['train'].items():
                base = metrics(a)
                if base['depth'] < .25:
                    continue
                x, y, z = [inject(sets[band].get(name), h, uniform)
                           for band in ('train', 'reserve', 'V')]
                trial = metrics(x)
                ahead = ((observed.id != name) & (observed.score >= trial['score'])).sum()
                picked = trial['eligible'] and ahead < 6
                outcome = test(trial, y, z)
                rows.append(dict(selected=picked, reserve_I=y is not None,
                                 covered_both=y is not None and z is not None,
                                 passed_I=outcome['i_pass'], passed_both=outcome['joint'],
                                 recovered=picked and outcome['joint']))
            tally.append(dict(uniform=uniform, fraction=h, n=len(rows), **pd.DataFrame(rows).sum()))
    result = pd.DataFrame(tally)
    result.to_csv(ROOT / 'recovery.csv', index=False)
    print(result.to_string(index=False))


def main(validate=False):
    sets = {b: {} for b in ('train', 'reserve', 'V')}
    for name, band, x in load(validate):
        y = measure(x, band)
        if y is not None:
            sets[band][name] = y
    training = pd.DataFrame([dict(id=name, **metrics(y)) for name, y in sets['train'].items()])
    order = training[training.eligible].sort_values(['score', 'id'], ascending=[False, True])
    top = order.head(6)
    choice = ROOT / 'predictions.csv'
    snapshot = top.to_csv(index=False, float_format='%.10g')
    print('Usable and eligible I discovery', len(training), len(order))
    print(top.to_string(index=False))
    if not validate:
        choice.write_text(snapshot)
        return
    assert choice.read_text() == snapshot
    details, decisions = [], []
    for name in top.id:
        a, b, v = [sets[band].get(name) for band in ('train', 'reserve', 'V')]
        decisions.append(dict(id=name, **test(metrics(a), b, v)))
        for key in sets:
            if name in sets[key]:
                details.append(dict(id=name, split=key, **metrics(sets[key][name])))
    pd.DataFrame(details).to_csv(ROOT / 'windows.csv', index=False, float_format='%.10g')
    checks = pd.DataFrame(decisions)
    print(checks.to_string(index=False))
    checks.to_csv(ROOT / 'checks.csv', index=False, float_format='%.10g')
    sensitivity(sets, order)


if __name__ == '__main__':
    main('--validate' in sys.argv)
