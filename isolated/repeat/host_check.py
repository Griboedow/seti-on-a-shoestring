"""Recompute the two-position fits independently from saved difference-image inputs."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def same(x, y):
    np.testing.assert_allclose(x, y, rtol=2.0e-7, atol=2.0e-7, equal_nan=True)


def gaia_test():
    q = pd.read_csv(ROOT / "host_gaia.csv")
    sky = ROOT.parent / "sky"
    anchor = q[q.label == "A"].transit_id.iloc[0]
    for r in q.itertuples(index=False):
        frame = pd.read_csv(sky / ("visits.csv.gz" if r.label == "A" else "references.csv.gz"))
        one = frame[(frame.source_id == r.source_id) & (frame.g_n_obs >= 7) & (frame.g_flux > 0)]
        near = one[one.transit_id == r.transit_id]
        other = one[one.transit_id != r.transit_id]
        assert len(near) == 1 and len(other) == r.n_other
        assert (anchor // 4096) % 32 == (r.transit_id // 4096) % 32
        same((r.transit_id // 131072 - anchor // 131072) * 0.0002048, r.seconds)
        same(1 - near.g_flux.iloc[0] / other.g_flux.median(), r.loss)


def images():
    rows = pd.read_csv(ROOT / "host_windows.csv")
    fits = pd.read_csv(ROOT / "host_fits.csv")
    assert ((rows.n >= 2) & (rows.before >= 4) & (rows.after >= 4)).equals(rows.ok)
    assert rows.ok.sum() * 2 == len(fits)
    summary = pd.read_csv(ROOT / "host_summary.csv")
    with np.load(ROOT / "host_stamps.npz") as data:
        refs, mid, pair = [data[k] for k in ("reference", "center", "xy")]
    y, x = np.indices((13, 13))
    assert np.all(
        (np.linalg.norm(pair[:, 0] - pair[:, 1], axis=1) > 0.45)
        & (np.linalg.norm(pair[:, 0] - pair[:, 1], axis=1) < 0.7)
    )
    for one in fits.itertuples(index=False):
        j = one.stamp
        ref = refs[j]
        change = ref - mid[j]
        radius = np.hypot(x - pair[j, :, 0].mean(), y - pair[j, :, 1].mean())
        basis = [np.ones_like(x), x, y]
        if one.model == "gradient":
            basis.extend([ref, *np.gradient(ref)])
        field = np.array(basis, dtype=float)
        ok = np.isfinite(change) & np.isfinite(field).all(axis=0)
        outer = (radius > 3) & (radius <= 5.8) & ok
        central = (radius <= 3) & ok
        coeff = np.linalg.pinv(field[:, outer].T) @ change[outer]
        diff = change[central] - coeff @ field[:, central]
        profiles, simulated = [], []
        for u, v in pair[j]:
            m = np.exp(-((x - u) ** 2 + (y - v) ** 2) / (2 * 0.8**2))
            m /= m.sum()
            profiles.append(m[central])
            correction = np.linalg.pinv(field[:, outer].T) @ m[outer]
            simulated.append(m[central] - correction @ field[:, central])
        a = np.array(profiles)
        same(np.linalg.solve(a @ a.T, a @ diff), [one.a, one.b])
        test = np.linalg.solve(a @ a.T, a @ np.asarray(simulated).T)
        same([one.mock_a, one.mock_b], test[1] / test.sum(axis=0))
    for r in summary[summary.width == 0.8].itertuples(index=False):
        found = fits[(fits.clock == r.clock) & (fits.model == r.model) & (fits.hours == r.hours)]
        assert len(found) == r.events
        same(found.total.mean(), r.total)
        if r.total > 0:
            same(found.b.sum() / found.total.sum(), r.b_fraction)
    primary = summary[summary.clock == "locked"]
    weak = summary[summary.clock == "T16 even"]
    assert len(primary) == len(weak) == 12
    assert (primary.total_lo > 0).all() and (primary.hi < 0.5).all()
    assert (weak.b_fraction < 0.5).all() and (weak.hi > 0.5).any() and (weak.total_lo < 0).any()
    print("Resolved Gaia visit,", len(fits), "position fits and the two host decisions verified.")


if __name__ == "__main__":
    gaia_test()
    images()
