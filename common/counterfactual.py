"""Change only masks on unaltered comparison light curves at the frozen times."""

import warnings

import numpy as np
import pandas as pd

from panels import GROUPS, load
from series import record, save, target_quarter

warnings.filterwarnings(
    "ignore", message="All-NaN slice encountered", category=RuntimeWarning
)


def series(y, good):
    a = np.where(good, y, np.nan)
    med = pd.DataFrame(a.T).rolling(49, center=True, min_periods=7).median().values.T
    resid = a - med
    scale = 1.4826 * np.nanmedian(
        np.abs(resid - np.nanmedian(resid, axis=1)[:, None]), axis=1
    )
    return resid, scale[:, None]


def compare(q, group):
    p = load(group, q.q)
    y = p["PDC"]
    raw, scale = series(y, p["own"])
    quality, _ = series(y, p["own"] & q.raw["valid"])
    shared, gain = series(y, p["good"])
    modes = {"native": raw, "quality": quality, "matched": shared}
    valid = np.isfinite(raw + quality + shared)
    z = {
        key: np.where(valid, np.clip(value / scale, -5.0, 5.0), np.nan)
        for key, value in modes.items()
    }
    z["refit"] = np.where(valid, np.clip(shared / gain, -5.0, 5.0), np.nan)
    summary = []
    for ep, w in q.weights.items():
        for i, kic in enumerate(p["kic"]):
            table = {key: record(w, v[i], 0.8) for key, v in z.items()}
            row = table["native"]
            if row["coverage"] < 0.8 - 1.0e-9:
                continue
            d = {
                "group": group,
                "quarter": q.q,
                "kic": kic,
                "episode": ep,
                "coverage": row["coverage"],
                "complete": row["complete"],
                "native_scale_ppm": scale[i, 0],
                "matched_scale_ppm": gain[i, 0],
            }
            for key, score in table.items():
                d[key + "_direct"] = score["direct"]
                d[key + "_contrast"] = score["contrast"]
                if key in modes:
                    r = record(w, np.where(valid[i], modes[key][i], np.nan), 0.8)
                    d[key + "_direct_ppm"] = r["mean_direct"]
            d["mask_delta"] = d["matched_contrast"] - d["quality_contrast"]
            d["mask_direct"] = d["matched_direct"] - d["quality_direct"]
            summary.append(d)
    return summary


def main():
    rows = []
    for q in range(9, 17):
        star = target_quarter(q)
        for group in GROUPS:
            if group == "local" and q not in [10, 15]:
                continue
            rows.extend(compare(star, group))
    data = pd.DataFrame(rows)
    save(data, "counterfactual.csv")
    samples = []
    for (group, ep), d in data.groupby(["group", "episode"]):
        r = {
            "group": group,
            "episode": ep,
            "nstars": len(d),
            "nexact": int(d.complete.sum()),
        }
        for k in [
            "native_contrast",
            "quality_contrast",
            "matched_contrast",
            "refit_contrast",
            "mask_delta",
            "mask_direct",
        ]:
            for name, q in [
                ("min", 0),
                ("q10", 0.10),
                ("median", 0.50),
                ("q90", 0.90),
                ("max", 1.0),
            ]:
                r[k + "_" + name] = d[k].quantile(q)
        samples.append(r)
    save(pd.DataFrame(samples), "mask_effects.csv")
    for ep in [3, 10]:
        sub = data[(data.episode == ep) & (data.group == "far_relay")]
        print(sub.nlargest(2, "refit_contrast").round(3).to_string(index=False))


if __name__ == "__main__":
    main()
