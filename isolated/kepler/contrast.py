"""Post hoc check of the unequal integration times across the common K2 dip."""

import json

import numpy as np
import pandas as pd
from k2_archive import read
from k2_measure import mad
from sources import ROOT, SCR, save
from tess import AP, data


def inputs():
    """Preserve the pointing episode and its two TESS image strips offline."""
    values = {}
    chosen = pd.read_csv(ROOT / "space19_stars.csv.gz").query("selected").epic.to_numpy(dtype="i4")
    values["epic"] = chosen
    lightcurves = [read(e) for e in chosen]
    for name in lightcurves[0]:
        values[name] = np.stack([d[name] for d in lightcurves])
    frames = pd.read_csv(ROOT / "tess_files.csv.gz").set_index("index")
    for idx in [7271, 7272]:
        key = frames.loc[idx, "key"].split("/")[-1]
        cache = SCR / "ffi"
        raw = json.loads((cache / (key + ".json")).read_text())["headers"].encode("ascii")
        values[f"header{idx}"] = np.frombuffer(raw, "u1")
        values[f"strip{idx}"] = np.load(cache / f"pixels_{idx}.npy")
    np.savez_compressed(ROOT / "episode.npz", **values)


def contrast(a, b):
    return np.divide(a - b, a + b, out=np.full_like(a, np.nan), where=(a > 0) & (b > 0))


def main():
    c = pd.read_csv(ROOT / "coarse.csv.gz").query("cad==168205")
    c = c[c.loss >= np.maximum(7 * c.sigma, 0.03)].set_index("epic")
    assert len(c) == 21
    stars = pd.read_csv(ROOT / "space19_stars.csv.gz").set_index("epic")
    rows, control = [], []
    for epic, r in data():
        if epic not in c.index:
            continue
        idx, x = r["index"], r["flux"]
        centers = np.flatnonzero(np.isin(idx, [7271, 7272]))
        assert idx[centers].tolist() == [7271, 7272]
        ref = np.flatnonzero((np.diff(idx) == 1) & (idx[:-1] >= 6775) & (idx[1:] <= 6947))
        pairs = contrast(x[ref], x[ref + 1])
        midpoint = c.loc[epic, "time"]
        step = stars.loc[epic, "step"]
        lo, hi = r["s"][centers], r["t"][centers]
        test = midpoint + np.array([-2, 0, 2])[:, None] / 86400
        dt = np.minimum(test + step / 2, hi) - np.maximum(test - step / 2, lo)
        assert np.all(dt > 0)
        weights = dt / (hi - lo)
        loss = c.loc[epic, "loss"]
        expected = [contrast(*(1 - f * loss * weights).T) for f in [1, 0.5]]
        observed = contrast(*x[centers])
        for j, radius in enumerate(AP):
            vals = pairs[:, j]
            finite = np.isfinite(vals)
            assert finite.sum() >= 100 and np.isfinite(observed[j])
            median = np.median(vals[finite])
            noise = max(0.001, mad(vals[finite]))
            y = observed[j] - median
            rows.append(
                {
                    "epic": epic,
                    "aperture": radius,
                    "loss": loss,
                    "w1": weights[1, 0],
                    "w2": weights[1, 1],
                    "first": x[centers[0], j],
                    "second": x[centers[1], j],
                    "reference": median,
                    "count": finite.sum(),
                    "sigma": noise,
                    "measured": y,
                    "expected": expected[0][1],
                    "half": expected[1][1],
                    "residual": (expected[0].min() - y) / noise,
                    "half_residual": (expected[1].min() - y) / noise,
                }
            )
            if radius == 1.8:
                control.append(pd.Series(vals[finite] - median, index=idx[ref[finite]]))
    d = pd.DataFrame(rows)
    ref = pd.concat(control, axis=1)
    ensemble = pd.DataFrame(
        {"first": ref.index, "stars": ref.count(axis=1), "measured": ref.median(axis=1)}
    )
    save(d, "contrast.csv")
    save(ensemble, "reference_contrasts.csv")
    print(
        d[d.aperture == 1.8][["expected", "measured", "half", "sigma", "residual", "half_residual"]]
        .describe()
        .round(5)
    )
    print(
        "all three apt.",
        (d.groupby("epic")[["residual", "half_residual"]].min() >= 5).sum().to_dict(),
    )
    print("ensemble", ensemble.measured.describe().round(6).to_dict())


if __name__ == "__main__":
    inputs()
    main()
