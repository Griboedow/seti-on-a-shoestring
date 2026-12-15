"""Exploratory paired color, saturation and position diagnostics, no variant selection."""

import numpy as np
import pandas as pd
from scipy.stats import theilslopes

from analyze import coeff, mad, scans
from prepare import ROOT, TARGET
from shared import F0, MEANS, PK, save

RATIO = 9.361759711982698 / 7.40739563


def transfer(frame):
    # Refit both fractional harmonics on exactly shared scan IDs and phases.
    v = frame.pivot(index="scan_id", columns="band", values="flux")
    if len(v.columns) != 2:
        return None
    v = v.dropna()
    n = len(v)
    if n < 8:
        return None
    phi = frame.groupby("scan_id").phase.mean().loc[v.index].to_numpy()
    a = np.sort(phi)
    if np.diff(np.r_[a, a[0] + 1]).max() > 0.4:
        return None
    run = frame.run.iloc[0]
    x = np.column_stack(
        [
            np.ones(n),
            np.cos(2 * np.pi * (phi - PK[run])),
            np.sin(2 * np.pi * (phi - PK[run])),
        ]
    )
    q = RATIO * MEANS[run, 2] / MEANS[run, 1]
    y = v.to_numpy()

    def compare(indices):
        a, b = [coeff(x[indices], y[indices, j])[1:] for j in (0, 1)]
        return np.r_[a, b, a - q * b]

    ix = np.arange(n)
    obs = compare(ix)
    jack = np.array([compare(np.delete(ix, j)) for j in ix])
    err = jack.std(axis=0) * np.sqrt(n - 1)
    return {
        "run": run,
        "designation": frame.designation.iloc[0],
        "n": n,
        "w1": obs[0],
        "w2": obs[2],
        "q": q,
        "diff": obs[4],
        "err": err[4],
        "quad_diff": obs[5],
        "quad_err": err[5],
        "corr": np.corrcoef(jack[:, 0], jack[:, 2])[0, 1],
        "loo_min": jack[:, 4].min(),
        "loo_max": jack[:, 4].max(),
    }


def main():
    phot = pd.read_csv(ROOT / "photometry.csv").query("method=='primary'")
    v = scans(phot)
    r = [transfer(group) for _, group in v.groupby(["run", "designation"])]
    colors = pd.DataFrame([row for row in r if row is not None])
    save(colors, "color.csv")
    print("Paired diagnostic")
    for run, z in colors.groupby("run"):
        ctl = z[z.designation != TARGET]
        target = z[z.designation == TARGET].iloc[0]
        m = MEANS[run, 1]
        print(
            run,
            "difference, jackknife (mJy)",
            round(m * target["diff"], 3),
            round(m * target.err, 3),
            "control count, median, MAD",
            len(ctl),
            round(m * ctl["diff"].median(), 3),
            round(m * mad(ctl["diff"]), 3),
        )
    catalog_rows = []
    rows = []
    for (run, b), block in phot.groupby(["run", "band"]):
        star = block[block.designation == TARGET]
        catalog_scans = pd.read_csv(ROOT.parent / "magnetic" / f"scans_{run}.csv")
        c0 = catalog_scans[
            (catalog_scans.name == "LHS 1817") & (catalog_scans.band == b)
        ]
        assert set(c0.scan_id) == set(star.scan_id)
        phi = 2 * np.pi * ((c0.bjd - 2458357.72859) / 0.30992678 - PK[run])
        x = np.column_stack([np.ones(len(phi)), np.cos(phi), np.sin(phi)])
        out = coeff(x, c0.y_mJy.to_numpy())
        catalog_rows.append(
            {
                "run": run,
                "band": b,
                "n": len(c0),
                "mean": out[0],
                "signed_mJy": out[1] * MEANS[run, b],
                "sine_mJy": out[2] * MEANS[run, b],
            }
        )
        g = block[block.role == "test"]
        c = g.groupby("designation").agg(
            n=("scan_id", "nunique"),
            mean=("flux", "median"),
            mag=("mag", "first"),
            nsat=("sat_core", "mean"),
            max_pixel=("max_pixel", "max"),
        )
        c = c[c.n >= 4]
        catalog = F0[b] * 10 ** (-0.4 * c.mag)
        point = theilslopes(np.log(c["mean"]), np.log(catalog))
        t = star[["shift_x", "shift_y"]].values
        rows.append(
            {
                "run": run,
                "band": b,
                "nsat": (star.sat_core > 0).sum(),
                "nwing_sat": star.sat_annulus.sum(),
                "min_radius": star.nearest.min(),
                "min_pixels": star.pixels.min(),
                "ncontrols": len(c),
                "nsat_controls": (c.nsat > 0).sum(),
                "slope": point.slope,
                "slope_low": point.low_slope,
                "slope_high": point.high_slope,
                "median_max_pixel": star.max_pixel.median(),
                "highest_pixel": star.max_pixel.max(),
                "median_wing": star.wing_weight.median(),
                "min_wing": star.wing_weight.min(),
                "max_wing": star.wing_weight.max(),
                "max_shift": np.max(np.linalg.norm(t, axis=1)),
                "neighbor_median": star.neighbor_ratio.median(),
                "neighbor_mad": mad(star.neighbor_ratio),
                "calibration_ratio": star.flux.median()
                / (F0[b] * 10 ** (-0.4 * star.mag.iloc[0])),
            }
        )
    save(pd.DataFrame(catalog_rows), "catalog_match.csv")
    stats = pd.DataFrame(rows)
    save(stats, "wings.csv")
    print(stats.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
