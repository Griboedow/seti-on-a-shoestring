"""Validate the frozen binary forecasts and inspect sampling and error cuts."""
import io
import tarfile

import numpy as np
import pandas as pd
from binary import ROOT, STAR, SECOND, HIGH_ORDER, predict
from search import GRID, SCR, SPLIT, stars, windows, summary

N = 10000


def series():
    r = stars()[STAR]
    groups = {}
    with tarfile.open(SCR/'phot.tar.gz', 'r|gz') as archive:
        for member in archive:
            parts = member.name.split('/')
            if not member.isfile() or len(parts) != 3 or parts[2].split('.')[0] != STAR:
                continue
            t, m, e = np.loadtxt(io.BytesIO(archive.extractfile(member).read()), ndmin=2).T
            band = parts[1]
            for label, cut in ([('V', t > 0)] if band == 'V' else
                               [('early', t < SPLIT), ('late', t >= SPLIT)]):
                ok = cut & (m > 10) & (m < 25) & (e > 0)
                ph = ((t[ok]-r.epoch)/r.p) % 1
                flux = 10.**(-.4*(m[ok]-(r.v if band == 'V' else r.i)))
                groups[label] = np.column_stack([np.floor(t[ok]), ph, flux, e[ok]])
    return groups


def night_median(t, f):
    days, n = np.unique(t, return_counts=True)
    if n.max(initial=0) <= 1:
        return np.median(f, axis=1)
    return np.median(np.stack([np.median(f[:, t == d], axis=1) for d in days]), axis=0)


def cadence(d, y, early, residual, seed, choose):
    """Simulate fixed windows. Repeat a restricted secondary scan only on early data."""
    if windows(d, SECOND) is None:
        return {}
    t, ph = d[:, :2].T
    # Draw only positions that can enter one of the tested windows.
    keep = (ph < .02) | (ph > .98) | ((ph > .45) & (ph < .55))
    refs = []
    if choose:
        for center in (1/6, 1/3, 2/3, 5/6):
            keep |= abs(ph-center) < .05
    for p0, span in [(0., SECOND), (SECOND, 1-SECOND)]:
        for off in [1/3, 2/3]:
            refs.append(abs(ph-p0-span*off) <= .05*span)
            keep |= refs[-1]
    t, ph, y = t[keep], ph[keep], y[keep]
    refs = [m[keep] for m in refs]
    rng = np.random.default_rng(seed)
    pred = np.broadcast_to(y, (N, len(y))).copy()

    def bins(x):
        return np.clip(np.floor(x/.2), 0, 4)

    for b in np.unique(bins(y)):
        draw = residual[bins(early) == b]
        if len(draw) < 20:
            draw = residual
        used = bins(y) == b
        pred[:, used] += rng.choice(draw-np.median(draw), size=(N, used.sum()))

    def med(mask):
        return night_median(t[mask], pred[:, mask])

    a = med(np.minimum(ph, 1-ph) <= .012)
    b = med(abs(ph-SECOND) <= .012)
    q = np.min([med(m) for m in refs], axis=0)
    f = 1-(a+b)/q
    result = dict(zip(['low', 'mid', 'high'], np.quantile(f, [.025, .5, .975])))
    result.update(positive=np.mean(f > 0), above_observed=np.mean(f >= summary(windows(d, SECOND))['f0']))
    if choose:
        ordered = sorted([j for j in range(len(GRID)) if .47-1e-8 <= GRID[j] <= .53+1e-8],
                         key=lambda j: (abs(j-88), j))
        best = np.full(N, np.inf)
        location = np.zeros(N)
        for j in ordered:
            m = abs(ph-GRID[j]) <= .012
            if len(np.unique(t[m])) < 4:
                continue
            val = med(m)
            location[val < best] = GRID[j]
            best = np.minimum(best, val)
        # Re-evaluate the reference arcs at the newly selected center.
        q2 = np.full_like(q, np.nan)
        for p in np.unique(location):
            m = location == p
            x = []
            for start, span in [(0., p), (p, 1-p)]:
                for off in (1/3, 2/3):
                    arc = abs(ph-start-span*off) <= .05*span
                    if len(np.unique(t[arc])) >= 4:
                        x.append(night_median(t[arc], pred[m][:, arc]))
            if len(x) == 4:
                q2[m] = np.min(x, axis=0)
        f2 = 1-(a+best)/q2
        result.update(scan_usable=np.isfinite(f2).sum(), scan_median=np.nanmedian(f2),
                      scan_positive=np.mean(f2 > 0), scan_above=np.mean(f2 >= summary(windows(d, SECOND))['f0']))
    return result


def summarize_cuts(groups):
    checks = []
    for label in ('early', 'late', 'V'):
        for maxerr in [.15, .5]:
            d = groups[label]
            g = d[d[:, 3] <= maxerr]
            half = .018 if label == 'V' else .012
            ph = (g[:, 1]+.5) % 1 - .5
            values = {}
            for j, p in enumerate([0., SECOND]):
                for k, step in enumerate([-1., 0., 1.]):
                    use = abs((ph-p-2*half*step+.5) % 1-.5) <= half
                    x = g[use, 2]
                    values.update({f'n{j+1}_{k}': len(x), f'med{j+1}_{k}': np.median(x) if len(x) else np.nan})
            w = windows(g, SECOND, label == 'V')
            checks.append(dict(epoch=label, limit=maxerr, n=len(g), **values, **(summary(w) if w else {})))
    return pd.DataFrame(checks)


def main():
    groups = series()
    table = summarize_cuts(groups)
    print(table.to_string(index=False), flush=True)
    table.to_csv(ROOT/'coverage.csv', index=False, float_format='%.10g')
    model_table = pd.read_csv(ROOT/'models.csv')
    curves = pd.read_csv(ROOT/'forecasts.csv')
    scores = []
    for i, row in model_table.iterrows():
        pars = row['cosi shift limb light1 light2 r1 r2 ratio'.split()].dropna().to_numpy(float)
        assert np.allclose(predict(curves.phase.to_numpy(), pars, HIGH_ORDER),
                           curves[row.model].to_numpy(), rtol=2e-8)
        for j, label in enumerate(['early', 'late']):
            d = groups[label]
            d = d[d[:, 3] <= .15]
            y = predict(d[:, 1], pars, HIGH_ORDER)
            residual = d[:, 2]-y
            if j == 0:
                early, train = y, residual
            mock = d.copy()
            mock[:, 2] = y
            w = windows(mock, SECOND)
            if w:
                obs = summary(windows(d, SECOND))['f0']
                f = summary(w)['f0']
            else:
                obs = f = np.nan
            sims = cadence(d, y, early, train, 870500+2*i+j, j == 0)
            scores.append(dict(model=row.model, epoch=label, n=len(y),
                               mean_abs=np.mean(abs(residual)), med_abs=np.median(abs(residual)),
                               bias=np.median(residual), forecast=f, observed=obs, **sims))
    df = pd.DataFrame(scores)
    print(df.to_string(index=False))
    df.to_csv(ROOT/'comparison.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    main()
