"""Offline cross-check from saved scan products and frame photometry.

No extraction or surface recalibration. Use explicit visit intercepts, paired
flux residuals, pairwise bootstrap contrasts and phase-rotated regressions.
"""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
COLUMNS = ["surface", "catalog", "frame", "raw", "surface_gain"]
METHODS = COLUMNS + ["difference"]
LABELS = ["early_even", "early_odd", "late_even", "late_odd"]
KEY = ["designation", "scan_id"]
PEAK = pd.read_csv(BASE/"epoch/fits.csv").query(
    "mode == 'joint' and band == 'rv' and elliptic == False").combined_W2.item()


def close(a, b):
    np.testing.assert_allclose(np.asarray(a, float), np.asarray(b, float),
                               atol=2e-10, rtol=2e-8, equal_nan=True)


def support(target, field):
    """Check all admissible dates using the calibration support requirements."""
    frames = pd.read_csv(HERE.parent/"remnant/frames.csv")
    phot = pd.read_csv(HERE/"photometry.csv.gz")
    phot["scan_id"] = frames.scan_id.iloc[phot["index"]].to_numpy()
    counts = frames.groupby("scan_id").size()
    phase = pd.read_csv(BASE/"floor/target.csv").query("run == 'neo'").set_index("scan_id")
    visits = pd.read_csv(BASE/"five/remnant/scales.csv").set_index("scan_id").visit
    assert len(counts) == 289 and len(frames) == 310
    assert not phot.duplicated(["index", "designation"]).any()
    close(phot.run, visits[phot.scan_id])
    for filled in [True, False]:
        for radius in [2., 3.5, 5.]:
            flux = ("corrected" if filled else "sum") + str(radius)
            gain = ("unit" if filled else "gain") + str(radius)
            good = phot.dropna(subset=[flux])
            usable = []
            for v, h in good.groupby("run"):
                c = h[h.role == "cal"]
                c = c[c.designation.map(c.designation.value_counts()) >= 4]
                parameters = c.designation.nunique() + h["index"].nunique() - 1 + 9
                if len(c) >= 15 and len(c) > parameters and set(c["index"]) == set(h["index"]):
                    usable.append(v)
            roles = ["target", "test"] if filled and radius == 3.5 else ["target"]
            d = good[good.run.isin(usable) & good.role.isin(roles)]
            expected = d.groupby(KEY).agg(raw=(flux, "mean"), response=(gain, "mean"),
                                          n=(flux, "size"), w2mpro=("w2mpro", "first"))
            expected = expected[expected.n == counts[expected.index.get_level_values(1)].values]
            t = target[(target.radius == radius) & (target.filled == filled)]
            close(t.catalog, phase.loc[t.scan_id, "y"])
            data = pd.concat([t, field]) if len(roles) == 2 else t
            actual = data.set_index(KEY).sort_index()
            assert actual.index.is_unique
            assert actual.index.equals(expected.index)
            close(actual[expected.columns], expected)
            close(data.frames, data.n)
            close(data.phase, phase.loc[data.scan_id, "phase"])
            close(data.visit, visits[data.scan_id])
            close(data.cell, 2 * (data.visit >= 12) + data.visit % 2)
            print(radius, "corrected" if filled else "strict", len(usable),
                  "calibrated visits,", len(t), "target scans")


def design(theta):
    return np.column_stack((np.cos(theta), np.sin(theta), np.cos(2*theta), np.sin(2*theta)))


def regress(visits, x, y):
    indicators = visits[:, None] == np.unique(visits)
    a = np.column_stack((x, indicators))
    b, _, rank, _ = np.linalg.lstsq(a, y, rcond=None)
    return b[:2] if rank == a.shape[1] else np.full_like(b[:2], np.nan)


def bootstrap(data, x, y):
    # All unordered pairs divided by visit size give the centered cross-products.
    terms, cells = [], []
    for _, h in data.groupby("visit"):
        ids = h.index.to_numpy()
        i, j = np.triu_indices(len(h), 1)
        z = np.column_stack((x[ids], y[ids]))
        diff = z[i] - z[j]
        terms.append((diff[:, :4].T @ diff / len(h)).ravel())
        cells.append(h.cell.iloc[0])
    rng = np.random.default_rng(1817)
    total = np.zeros((5000, len(terms[0])))
    for c in sorted(set(cells)):
        part = np.asarray(terms)[np.array(cells) == c]
        total += rng.multinomial(len(part), np.ones(len(part))/len(part), 5000) @ part
    z = total.reshape(5000, 4, -1)
    valid = np.linalg.matrix_rank(z[:, :, :4]) == 4
    z = z[valid]
    b = np.linalg.solve(z[:, :, :4], z[:, :, 4:])
    return len(b), np.percentile(b[:, 0], [2.5, 97.5], axis=0)


def target_scores(target):
    scores = pd.read_csv(HERE/"scores.csv").set_index(
        ["radius", "filled", "group", "method"]).sort_index()
    omissions = pd.read_csv(HERE/"omissions.csv").set_index(
        ["radius", "filled", "omit", "method"]).sort_index()
    assert scores.index.is_unique and omissions.index.is_unique
    n = 0
    groups = target.groupby(["radius", "filled"])
    for key, g in groups:
        d = g.reset_index(drop=True)
        v = d.visit.to_numpy()
        x = design(2*np.pi*(d.phase.to_numpy() - PEAK))
        flux = d[COLUMNS] / d.groupby("visit")[COLUMNS].transform("mean")
        flux["difference"] = flux.surface - flux.catalog
        y = flux.to_numpy()
        for i, label in enumerate(["all"] + LABELS):
            mask = np.ones(len(d), bool) if not i else d.cell.to_numpy() == i-1
            r = scores.loc[key + (label,)].loc[METHODS]
            close(r.scans, mask.sum())
            close(r.visits, len(set(v[mask])))
            close(r[["cosine", "sine"]].T, regress(v[mask], x[mask], y[mask]))
        deleted = []
        for visit in np.unique(v):
            m = v != visit
            b = regress(v[m], x[m], y[m])[0]
            close(omissions.loc[key + (visit,)].loc[METHODS].cosine, b)
            deleted.append(b)
        n += len(deleted)*len(METHODS)
        r = scores.loc[key + ("all",)].loc[METHODS]
        close(r.minimum, np.min(deleted, axis=0))
        close(r.maximum, np.max(deleted, axis=0))
        close(r.without_2015, regress(v[v != 5], x[v != 5], y[v != 5])[0])
        valid, intervals = bootstrap(d, x, y)
        close(r.valid, valid)
        close(r[["low", "high"]].T, intervals)
    assert len(scores) == len(groups)*5*len(METHODS) and n == len(omissions)
    print("Verified", len(scores), "scores,", n, "deletions and all bootstrap intervals.")


def controls(field):
    stars = pd.read_csv(HERE/"stars.csv").set_index("star")
    assert stars.index.is_unique
    trials = pd.read_csv(HERE/"trials.csv")
    assert set(field.designation) == set(stars.index) == set(trials.star)
    eligible, flags = [], {}
    angles = np.linspace(0, 2*np.pi, 32, endpoint=False)
    for name, g in field.groupby("designation"):
        r = stars.loc[name]
        h = trials[trials.star == name].sort_values("angle")
        close(h.angle, angles)
        v = g.visit.to_numpy()
        theta = 2*np.pi*(g.phase.to_numpy() - PEAK)
        response = g.response / g.groupby("visit").response.transform("median")
        nominal = g.surface / g.groupby("visit").surface.transform("mean")
        b = regress(v, design(theta), nominal.to_numpy())
        close([r.cosine, r.sine], b)
        close([r.visits, r.scans, r.mag], [len(set(v)), len(g), g.w2mpro.iloc[0]])
        assert r.matched == (abs(r.mag - 7.777) <= .5)
        ok = len(set(v)) >= 15 and len(g) >= 120 and np.isfinite(b[0])
        assert r.eligible == ok
        if ok:
            eligible.append(b[0])
        results = []
        for angle in angles:
            shifted = theta - angle
            plus = nominal + .006*response*np.cos(shifted)
            plus /= plus.groupby(g.visit).transform("mean")
            results.append(regress(v, design(shifted), np.column_stack((nominal, plus)))[0])
        close(h[["control", "injected"]], results)
        flags[name] = results
    threshold = np.percentile(eligible, 95)
    close(stars.cut, threshold)
    for star, results in flags.items():
        close(stars.loc[star, ["false", "recovered"]], (np.asarray(results) > threshold).sum(0))
    ok = stars[stars.eligible]
    print(len(ok), "eligible,", ok.matched.sum(), "matched,", ok["false"].sum(),
          "false and", ok.recovered.sum(), "recovered in", len(ok)*32, "eligible trials.")


if __name__ == "__main__":
    target = pd.read_csv(HERE/"target.csv")
    field = pd.read_csv(HERE/"field.csv")
    support(target, field)
    target_scores(target)
    controls(field)
