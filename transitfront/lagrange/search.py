"""K2. Freeze early nominations before scoring later orbits with --validate."""
from pathlib import Path
import sys

from astropy.io import fits
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent / 'scratch/lagrange'
N_RANDOM = 19999


def prepare(path, mask):
    with fits.open(path, memmap=False) as ff:
        q = ff[0].header
        h = ff[1].header
        lc = ff[1].data
        assert q['KEPLERID'] == mask.epic.iloc[0] and h['BJDREFI'] == 2454833
        t = lc['TIME'].astype(float) + h['BJDREFI'] + h.get('BJDREFF', 0.)
        exposure = float(h['TIMEDEL'])
        flux = np.array([lc['PDCSAP_FLUX'], lc['SAP_FLUX']], dtype=float)
        ok = (lc['SAP_QUALITY'] == 0) & np.isfinite(t)
        ok &= np.isfinite(flux).all(axis=0) & (flux > 0).all(axis=0)
        if ok.sum() < 10:
            return
        flux = flux / np.median(flux[:, ok], axis=1)[:, None] - 1
        for r in mask.itertuples():
            p = r.pl_orbper
            dt = abs((t - r.pl_tranmid + p/2) % p - p/2)
            ok &= dt > .7*r.pl_trandur/24 + exposure/2
        if ok.sum() < 10:
            return
        return t[ok], flux[:, ok], exposure, q['CAMPAIGN']


def measure(t, center, duration, exposure):
    lo, hi = np.searchsorted(t, center + duration * np.array([-1.8, 1.8]), side='left')
    x = (t[lo:hi]-center) / duration
    mid = abs(x) <= .45
    base = abs(x) >= .8
    if not mid.any() or base.sum() < 3 or not (x <= -.8).any() or not (x >= .8).any():
        return
    # Positive depth = fitted baseline minus mean central flux.
    w = -mid.astype(float)/mid.sum()
    design = np.column_stack([np.ones(len(x)), x])
    w[base] = design[mid].mean(axis=0) @ np.linalg.pinv(design[base])
    # Response to a uniform shadow across one duration, integrated over a cadence.
    half = exposure/(2*duration)
    fraction = np.maximum(0., np.minimum(x+half, .5)-np.maximum(x-half, -.5)) / (2*half)
    return slice(lo, hi), w, -w @ fraction


def windows(curves, r, offset):
    p, d, epoch = r.pl_orbper, r.pl_trandur/24, r.pl_tranmid
    pairs = []
    for t, flux, exp, campaign in curves:
        lo = int(np.ceil((t[0]-epoch)/p))
        hi = int(np.floor((t[-1]-epoch)/p))
        for n in range(lo, hi+1):
            tc = epoch + n*p
            pair = [measure(t, tc+sign*offset*p, d, exp) for sign in (-1, 1)]
            if None not in pair:
                pairs.append((n, campaign, flux, pair))
    pairs.sort(key=lambda x: x[0])
    assert len({q[0] for q in pairs}) == len(pairs)
    return pairs


def extract(pairs):
    rows = []
    for _, campaign, flux, pair in pairs:
        depths = [flux[:, sl] @ w for sl, w, _ in pair]
        rows.append([*depths[0], *depths[1], pair[0][2], pair[1][2], campaign])
    a = np.array(rows)
    return a[:, [0, 2]], a[:, [1, 3]], a[:, 4:6], a[:, 6].astype(int)


def clip(x):
    med = np.median(x, axis=0)
    scale = 1.4826 * np.median(abs(x-med), axis=0)
    return np.clip(x, med-4*scale, med+4*scale)


def area(x):
    a, b = (x - x.mean(axis=0)).T
    denom = a@a + b@b
    return -2*(a@b)/denom if denom > 0 else 0.


def estimate(x):
    x = clip(x)
    mean = x.mean(axis=0)
    coef = area(x)
    good = min(mean) > 0 and min(mean)*3 >= max(mean) and coef >= .4
    return dict(n=len(x), lead_ppm=1e6*mean[0], trail_ppm=1e6*mean[1], area=coef,
                score=coef*np.sqrt(len(x)-1), eligible=bool(good))


def permutation(x, campaigns, seed):
    a, b = (x-x.mean(axis=0)).T
    random = np.random.default_rng(seed)
    sums = np.zeros(N_RANDOM)
    for c in np.unique(campaigns):
        ok = campaigns == c
        perm = random.permuted(np.broadcast_to(b[ok], (N_RANDOM, ok.sum())), axis=1)
        sums += perm @ a[ok]
    tol = 1e-12*(a@a+b@b)
    return (1 + np.sum(sums <= (a@b)+tol)) / (N_RANDOM+1)


def check(record, seed, detail=False):
    x, aperture, response, campaigns = record
    s = estimate(x)
    raw = area(clip(aperture))
    s['aperture_area'] = raw
    s['rank'] = permutation(clip(x), campaigns, seed) if detail or (s['eligible'] and raw > 0) else np.nan
    s['passed'] = bool(s['eligible'] and raw > 0 and s['rank'] <= .005)
    return s


def shifted(x, n):
    # Compare genuinely adjacent orbits. Missing pairs do not count as adjacent.
    use = np.diff(n) == 1
    return area(clip(np.column_stack([x[:-1, 0][use], x[1:, 1][use]]))) if use.sum() >= 3 else np.nan


def data(test, offset=1/6):
    targets = pd.read_csv(ROOT / 'selection.csv')
    md = pd.read_csv(ROOT / 'mask.csv')
    files = pd.read_csv(ROOT / 'files.csv').local
    inputs = [SCR / name for name in files if name.endswith('.fits')]
    assert len(inputs) == 407 and all(p.exists() for p in inputs)
    rows, events = [], {}
    for epic, stars in targets.groupby('epic'):
        mask = md[md.epic == epic]
        files = sorted(p for p in inputs if p.name.startswith(f'ktwo{epic}-c'))
        curves = [a for p in files if (a := prepare(p, mask)) is not None]
        for r in stars.itertuples():
            pairs = windows(curves, r, offset)
            m = len(pairs)//2
            if m < 7:
                continue
            train = extract(pairs[:m])
            rows.append(dict(planet=r.pl_name, epic=epic, status=r.disposition,
                             **estimate(train[0]), later=len(pairs)-m))
            if test:
                events[r.pl_name] = (train, extract(pairs[m:]), np.array([p[0] for p in pairs[m:]]))
    return pd.DataFrame(rows), events


def select(df):
    return (df[df.eligible].sort_values(['score', 'planet'], ascending=[False, True])
            .drop_duplicates('epic').head(6))


def test_choices(df, events):
    checks = []
    for r in select(df).itertuples():
        _, later, n = events[r.planet]
        checks.append(dict(planet=r.planet, **check(later, r.epic, True),
                           next_orbit=shifted(later[0], n)))
    return pd.DataFrame(checks) if checks else pd.DataFrame(columns=["planet", "passed"])


def simulated(df, events):
    random = np.random.default_rng(6012017)
    rows = []
    for level in (.001, .005):
        for linked in (True, False):
            for r in df.itertuples():
                train, late, n = events[r.planet]
                trials = []
                for pdc, sap, response, campaigns in (train, late):
                    amounts = random.choice([.1, .9], size=response.shape)
                    if linked:
                        amounts[:, 1] = 1 - amounts[:, 0]
                    loss = level * amounts * response
                    trials.append((pdc+loss, sap+loss, response, campaigns))
                early = estimate(trials[0][0])
                # One injected ephemeris at a time, keeping competitors fixed.
                others = df[(df.epic != r.epic) & df.eligible & (df.score >= early['score'])]
                own = df[(df.epic == r.epic) & (df.planet != r.planet) &
                         df.eligible & (df.score >= early['score'])]
                picked = early['eligible'] and others.epic.nunique() < 6 and len(own) == 0
                late_ok = check(trials[1], r.epic)['passed']
                rows.append(dict(total=level, linked=linked, status=r.status, selected=picked,
                                 late=late_ok, recovered=picked and late_ok,
                                 throughput=np.median(late[2])))
    return pd.DataFrame(rows).groupby(['total', 'linked', 'status']).agg(
        n=('late', 'size'), selected=('selected', 'sum'), late=('late', 'sum'),
        recovered=('recovered', 'sum'), throughput=('throughput', 'median')).reset_index()


def main(test):
    df, events = data(test)
    choices = select(df)
    print(df.groupby('status').eligible.agg(['size', 'sum']), df.epic.nunique(), 'stars')
    print(choices.to_string(index=False))
    path = ROOT / 'predictions.csv'
    snapshot = choices.to_csv(index=False, float_format='%.10g')
    if not test:
        path.write_text(snapshot)
        df.to_csv(ROOT / 'early.csv', index=False, float_format='%.10g')
        return
    assert path.read_text() == snapshot
    for name, result in [('checks', test_choices(df, events)), ('recovery', simulated(df, events))]:
        print(result.to_string(index=False))
        result.to_csv(ROOT / f'{name}.csv', index=False, float_format='%.10g')
    control, ev = data(True, offset=.25)
    comparison = test_choices(control, ev)
    print('Quarter orbit control', len(control), len(comparison), comparison.to_string(index=False))
    comparison.to_csv(ROOT / 'quarter.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    main('--validate' in sys.argv)
