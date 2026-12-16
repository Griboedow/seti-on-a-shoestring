"""Propagate the spectroscopic clock and W2 scan errors through the phase matches."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def phases(t):
    source = ROOT.parent / "epoch"
    orbit = pd.read_csv(source / "fits.csv").query("mode == 'joint' and band == 'rv' and not elliptic")
    draws = pd.read_csv(source / "rv.csv.gz")
    assert len(orbit) == 1 and len(draws) == 4096 and draws.converged.all()
    # The UTC date establishes only the integer cycle. Use the archived
    # barycentric phase for the fractional cycle and preserve correlated clocks.
    p, e = orbit[["period", "epoch"]].iloc[0]
    rough = (t.mjd.to_numpy() + 2400000.5 - e) / p
    frac = t.phase.to_numpy()
    cycle = np.rint(rough - frac) + frac
    assert np.max(abs(rough - cycle)) < .03
    dt = cycle[None, :] * p + (e - draws.epoch.to_numpy()[:, None])
    return np.vstack([frac, (dt / draws.period.to_numpy()[:, None]) % 1])


def matches(ph, labels):
    # First row uses the central ephemeris for a check against match.py.
    early = np.flatnonzero(labels < 2)
    result = np.full((len(ph), len(early), 21), -1, dtype=int)
    for j in range(2, 23):
        late = np.flatnonzero(labels == j)
        d = np.abs((ph[:, early, None] - ph[:, None, late] + .5) % 1 - .5)
        i = d.argmin(axis=2)
        result[:, :, j-2] = np.where(d.min(axis=2) <= .025, late[i], -1)
    return early, result


def estimate(ph, flux, scale, early, indices):
    reference = flux[np.arange(len(flux))[:, None, None], indices] / scale
    reference[indices < 0] = np.nan
    ok = np.isfinite(reference).sum(axis=2) >= 4
    loss = flux[:, early] - np.nanmedian(reference, axis=2)
    p = ph[:, early]

    def side(mask):
        keep = mask & ok
        n = keep.sum(axis=1)
        return np.where(keep, loss, 0).sum(axis=1) / np.where(n >= 2, n, np.nan)

    bright = side(np.minimum(p, 1-p) <= .125)
    faint = side(np.abs(p - .5) <= .125)
    return np.column_stack([bright, faint, bright - faint])


def run():
    t = pd.read_csv(ROOT / "target.csv")
    fits = pd.read_csv(ROOT / "fits.csv").query("star == 0").sort_values("visit")
    visits = pd.read_csv(ROOT / "visits.csv").pivot(index="early", columns="visit", values="scale")
    labels = abs(t.mjd.to_numpy()[:, None] - fits.mjd.to_numpy()).argmin(axis=1)
    assert np.array_equal(np.bincount(labels), fits.n)
    ph = phases(t)
    early, idx = matches(ph, labels)
    central = pd.read_csv(ROOT / "matched_sides.csv").query("part == 'all' and width == .125")
    flux = np.broadcast_to(t.y.to_numpy(), ph.shape)
    rng = np.random.default_rng(18170744)
    noise = rng.normal(size=flux.shape) / np.sqrt(t.w.to_numpy())
    noise[0] = 0
    rows = []
    for mode, f in [("orbit", flux), ("orbit_scans", flux + noise)]:
        for j in (0, 1):
            use = labels[early] == j
            values = estimate(ph, f, visits.loc[j].to_numpy(), early[use], idx[:, use])
            metrics = ["bright", "faint", "difference"]
            baseline = central[central.early == j][metrics].to_numpy()[0]
            np.testing.assert_allclose(values[0], baseline, rtol=0, atol=1e-8)
            valid = values[1:][np.isfinite(values[1:]).all(axis=1)]
            for k, metric in enumerate(metrics):
                lo, med, hi = np.quantile(valid[:, k], [.025, .5, .975])
                rows.append(dict(mode=mode, early=j, metric=metric, valid=len(valid),
                                 total=len(values)-1, lo=lo, median=med, hi=hi))
    d = pd.DataFrame(rows)
    print(d.round(3).to_string(index=False))
    d.to_csv(ROOT / "matched_errors.csv", index=False, float_format="%.10g", lineterminator="\n")


if __name__ == "__main__":
    run()
