"""Diagnostic linear combination of the three preselected inner radii.

Choose weights by cross-validated calibration-star precision, independently of
target flux, bright comparisons, signals, phases or fitted amplitude ratios.
"""

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from analyze import fit, mad, scans, summary
from prepare import ROOT, SCRATCH
from shared import F0, save

METHODS = ["inner", "primary", "outer"]


def refs(frames):
    parts = []
    for r in frames.itertuples():
        for b in (1, 2):
            stem = f"{r.scan_id}{r.frame_num:03d}-w{b}"
            raw = pd.read_csv(SCRATCH / f"{stem}-all.csv")
            a = raw[raw.role.eq("cal") & raw.ok].copy()
            a["ratio"] = a.raw / (F0[b] * 10 ** (-0.4 * a.mag))
            a["ratio"] /= a.groupby("method").ratio.transform("median")
            res = a.pivot(index="designation", columns="method", values="ratio")[
                METHODS
            ].dropna()
            parts.append(res.reset_index().assign(run=r.run, band=b))
    return pd.concat(parts, ignore_index=True)


def weights(v):
    # Robust loss above 6% and convex weights keep any one radius from
    # acquiring leverage through amplified subtraction of other radii.
    def loss(w):
        u = np.abs(v @ w)
        return np.mean(np.where(u < 0.06, u * u, 0.12 * u - 0.0036))

    result = minimize(
        loss,
        np.ones(3) / 3,
        method="SLSQP",
        constraints=[{"type": "eq", "fun": lambda w: np.sum(w) - 1}],
        bounds=[(0, 1)] * 3,
        options={"ftol": 1.0e-12},
    )
    assert result.success
    return result.x


def estimate(cal, q):
    v = cal[METHODS].to_numpy() - 1
    group = pd.factorize(cal.designation, sort=True)[0] % 5
    held = np.zeros(len(v))
    for k in range(5):
        ix = group == k
        held[ix] = v[ix] @ weights(v[~ix])
    w = weights(v)
    info = {
        "w15": w[0],
        "w20": w[1],
        "w25": w[2],
        "cv": mad(held),
        "before": mad(v[:, 1]),
    }
    keys = ["designation", "scan_id", "frame_num"]
    z = q[q.method == "primary"].copy().set_index(keys)
    for col in ["flux", "flux_added"]:
        a = q.pivot(index=keys, columns="method", values=col)[METHODS].dropna()
        z[col] = a @ w
    t = scans(
        z.reset_index().dropna(subset=["flux", "flux_added"]).assign(method="blend")
    )
    h = pd.DataFrame([fit(g) for _, g in t.groupby("designation")])
    return {**summary(h), **info}


def main():
    phot = pd.read_csv(ROOT / "photometry.csv")
    cal = refs(pd.read_csv(ROOT / "frames.csv"))
    rows = []
    for (run, b), s in phot.groupby(["run", "band"]):
        c = cal[(cal.run == run) & (cal.band == b)]
        rows.append(estimate(c, s))
    s = pd.DataFrame(rows)
    save(s, "combined.csv")
    print(
        s[
            [
                "run",
                "band",
                "w15",
                "w20",
                "w25",
                "before",
                "cv",
                "signed_mJy",
                "err_mJy",
                "upper_mJy",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
