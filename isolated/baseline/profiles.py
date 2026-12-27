"""Export the measured frames behind both equal-size estimates at each Gaia time."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def profile(target, forecast):
    with np.load(ROOT / f"s{target.sector}_{target.source_id}.npz", allow_pickle=False) as archive:
        dt = (archive["t"] - target.tdb) * 24
        center = np.argmin(abs(dt))
        ids = archive["index"]
        f = archive["flux"].astype(float)
        e = archive["err"]
        v, u = np.indices((21, 21))
        radius = np.hypot(u - archive["x"], v - archive["y"])
        valid = np.isfinite(f) & np.isfinite(e) & (e > 0)
        clean = (archive["quality"] == 0) & valid[:, radius <= 3].all(1) & (abs(dt) <= 20)
    assert clean[center] and abs(dt[center]) <= 0.25
    aperture = radius <= 2
    sky = (radius > 3) & (radius <= 9)
    rows = []
    for i in np.flatnonzero(clean):
        change = f[i] - f[center]
        annulus = sky & valid[center] & valid[i]
        assert annulus.sum() >= 100
        delta = np.sum(change[aperture] - np.median(change[annulus]))
        rows.append(
            (
                target.source_id,
                target.sector,
                ids[i],
                dt[i],
                delta,
                delta / forecast.expected,
                i == center,
            )
        )
    result = pd.DataFrame(
        rows, columns=["source_id", "sector", "index", "hours", "rate", "fraction", "center"]
    )
    for name in ("near", "far"):
        result[name] = False
        for sign, label in [(-1, "before"), (1, "after")]:
            lag = (result.hours - dt[center]) * sign
            if name == "near":
                use = (lag > 0) & (lag <= 3.5) & ((result["index"] - ids[center]).abs() <= 6)
                distance = lag
            else:
                use = (sign * result.hours).between(10, 20)
                distance = (result.hours - 15 * sign).abs()
            selected = distance[use].nsmallest(4).index
            assert len(selected) == 4
            result.loc[selected, name] = True
            np.testing.assert_allclose(
                result.loc[selected, "fraction"].median(),
                getattr(forecast, f"{name}_{label}"),
                atol=1.0e-10,
            )
    return result


def run(write):
    targets = pd.read_csv(ROOT / "ranked.csv").set_index("source_id", drop=False)
    ref = pd.read_csv(ROOT / "equal.csv")
    curves = pd.concat(
        [profile(targets.loc[r.source_id], r) for r in ref[ref["shift"] == 0].itertuples()],
        ignore_index=True,
    )
    file = ROOT / "profiles.csv"
    if write:
        curves.to_csv(file, index=False, float_format="%.14g")
    pd.testing.assert_frame_equal(pd.read_csv(file), curves, rtol=1e-10, atol=1e-10)
    assert curves.center.sum() == 13 and curves.near.sum() == curves.far.sum() == 104
    print(
        len(curves),
        "frames, both sets of eight references verified for all 13 central measurements.",
    )


if __name__ == "__main__":
    run("--write" in sys.argv)
