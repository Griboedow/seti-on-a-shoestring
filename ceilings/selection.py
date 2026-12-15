"""Repeat the full early ranking with independent jitter on each flare."""
from levels import ROOT, np, pd, events, save

def sample():
    x = pd.read_csv(events())
    d = pd.read_csv(ROOT.parent / 'footprints/visits.csv.gz')
    remove = pd.read_csv(ROOT.parent / 'footprints/predictions.csv').tic
    arrivals = set(d.loc[d.Tmag.between(9., 15.) & ~d.tic.isin(remove), 'tic'])
    groups = []
    for tic, star in x[x.TIC.isin(arrivals)].sort_values('peak_time').groupby('TIC'):
        if len(star) >= 6 and star.sector.nunique() >= 2:
            groups.append((tic, star.amplitude.to_numpy(), star.timescale.to_numpy()))
    return groups

def scores(amp, width):
    k = np.argsort(-amp, kind='stable', axis=1)[:, :3]
    b = np.take_along_axis(amp, k, axis=1)
    w = width[k]
    keep = ((b[:, 1] >= .01) & (b[:, 1] <= .50) & (w.min(1) > 0) &
            (w.max(1) >= 1.5 * w.min(1)))
    out = np.full(len(amp), np.inf)
    out[keep] = (b[keep, 0] - b[keep, 2]) / b[keep, 1]
    return out

def run():
    groups = sample()
    real = sorted((scores(a[None, :], w)[0], tic) for tic, a, w in groups)
    eligible = [(f, t) for f, t in real if np.isfinite(f)]
    frozen = pd.read_csv(ROOT / 'levels.csv')
    assert len(eligible) == 1283
    assert [t for _, t in eligible[:512]] == frozen.tic.tolist()
    limit = eligible[0][0]
    assert np.isclose(limit, frozen.spread.iloc[0], atol=1e-14, rtol=0.)
    trials = 8192
    rows = []
    for scale in (.05, .1, .2):
        rng = np.random.default_rng(20261215)
        best = np.full(trials, np.inf)
        counts = np.zeros(trials, dtype=int)
        for tic, a, width in groups:
            chunk = max(1, 1000000 // len(a))
            for i in range(0, trials, chunk):
                sl = slice(i, i + chunk)
                draws = rng.normal(0., scale, (len(best[sl]), len(a)))
                score = scores(np.round(a * np.exp(draws), 5), width)
                best[sl] = np.minimum(best[sl], score)
                counts[sl] += np.isfinite(score)
        rows.append(dict(log_sigma=scale, trials=trials, stars=len(groups),
                         median_eligible=np.median(counts), real_min=limit,
                         median_min=np.median(best), at_least_as_close=(best <= limit).sum(),
                         fraction=np.mean(best <= limit)))
        print(rows[-1], flush=True)
    save(pd.DataFrame(rows), 'selection.csv')

if __name__ == '__main__':
    run()
