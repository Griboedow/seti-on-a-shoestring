"""Audit the 11-second repeat and a locally specified image-edge prediction."""

import numpy as np
import pandas as pd
from astropy.io import fits

from prepare import ROOT, SCRATCH, TARGET
from shared import F0, INJECT, PK, save


def ratios(frames):
    ans = []
    for r in frames.itertuples():
        for b in (1, 2):
            stem = f"{r.scan_id}{r.frame_num:03d}-w{b}"
            raw = pd.read_csv(SCRATCH / f"{stem}-all.csv")
            a = raw[raw.ok & ~raw.method.eq("no_neighbor")].copy()
            a["ratio"] = a.raw / (F0[b] * 10 ** (-0.4 * a.mag))
            gain = a.loc[a.role.eq("cal")].groupby("method").ratio.median()
            a["ratio"] /= a.method.map(gain)
            if r.scan_id == "02773a":
                a["mjd_image"] = fits.getheader(SCRATCH / f"{stem}-int-1b.fits")[
                    "MJD_OBS"
                ]
            ans.append(a)
    return pd.concat(ans, ignore_index=True)


def repeated(z):
    key = ["band", "method", "designation", "role", "mag"]
    cols = ["ratio", "x", "y", "sat_core", "mjd_image", "phase"]
    a, b = [
        z[(z.scan_id == "02773a") & (z.frame_num == frame)][key + cols]
        for frame in (185, 186)
    ]
    pair = a.merge(b, on=key, suffixes=("_185", "_186"))
    pair["delta_s"] = (pair.mjd_image_186 - pair.mjd_image_185) * 86400
    pair["change"] = (
        2 * (pair.ratio_186 - pair.ratio_185) / (pair.ratio_186 + pair.ratio_185)
    )
    for frame in (185, 186):
        frac = pair.band.map({j: INJECT["four", j] for j in (1, 2)})
        pair[f"pred{frame}"] = 1 + frac * np.cos(
            2 * np.pi * (pair[f"phase_{frame}"] - PK["four"])
        )
    pair["pred_target"] = np.where(
        pair.designation.eq(TARGET),
        2 * (pair.pred186 - pair.pred185) / (pair.pred186 + pair.pred185),
        np.nan,
    )
    return pair.drop(columns=["pred185", "pred186"])


def edge(z):
    rows = []
    for (run, b, method), d in z[z.role.eq("cal")].groupby(["run", "band", "method"]):
        a = d[(d.y >= 32) & (d.y < 96)]
        t = d[d.y >= 984]
        row = {"run": run, "band": b, "method": method}
        for key, f in [("low", a), ("high", t)]:
            row[key + "_n"] = len(f)
            row[key + "_stars"] = f.designation.nunique()
            row[key + "_median"] = f.ratio.median()
        row["high_minus_low"] = t.ratio.median() - a.ratio.median()
        medians = pd.concat(
            [g.groupby(["scan_id", "frame_num"]).ratio.median() for g in (a, t)], axis=1
        ).dropna()
        deltas = medians.iloc[:, 1] - medians.iloc[:, 0]
        row["matched_frames"] = len(deltas)
        row["negative_frames"] = int((deltas < 0).sum())
        row["med_difference_by_frame"] = deltas.median()
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    z = ratios(pd.read_csv(ROOT / "frames.csv"))
    rep = repeated(z)
    save(rep, "repeat.csv")
    print(
        rep[rep.role.eq("target")][
            ["method", "band", "delta_s", "change", "pred_target"]
        ]
        .round(5)
        .to_string(index=False)
    )
    result = edge(z)
    save(result, "edge.csv")
    print(result.round(4).to_string(index=False))
    near = z[z.role.eq("cal") & z.method.eq("primary")]
    bins = np.r_[np.arange(0, 984, 32), 984, 1016]
    groups = near.groupby(
        ["run", "band", pd.cut(near.y, bins, right=False)], observed=True
    )
    records = []
    for (run, b, i), a in groups:
        records.append(
            {
                "run": run,
                "band": b,
                "y_lo": i.left,
                "y_hi": i.right,
                "n": len(a),
                "median": a.ratio.median(),
                "q25": a.ratio.quantile(0.25),
                "q75": a.ratio.quantile(0.75),
            }
        )
    save(pd.DataFrame(records), "detector_rows.csv")


if __name__ == "__main__":
    main()
