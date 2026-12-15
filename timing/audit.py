"""Compare the disputed midpoint with all other measured epochs of Kepler-1312 b."""

import numpy as np
import pandas as pd

from remeasure import ROOT, companion_deficit, detrend, shared_path, tables, timing


def audit():
    k = 2675.01
    e, m = tables()
    star = m.loc[k]
    koi = pd.read_csv(shared_path("koi.csv.gz"))
    other = koi[
        (koi.kepid == star.KIC)
        & (koi.kepoi_name.str[1:].astype(float) != k)
        & (koi.koi_disposition == "CONFIRMED")
    ]
    light = pd.read_csv(ROOT / "snippets.csv.gz")
    sub = light[light.KOI == k].merge(e[e.KOI == k], on=["KOI", "N"])
    sub["other"] = companion_deficit(sub, other)
    fit = pd.read_csv(ROOT / "rechecked.csv")
    flags = pd.read_csv(ROOT / "quality.csv")
    results = []
    for col in ("sap", "pdc"):
        f = fit[(fit.KOI == k) & (fit.photometry == col) & ~fit.correct_other].iloc[0]
        shape = f[
            ["shape_ppm", "duration_min", "ingress_fraction", "shape_epoch"]
        ].to_numpy(dtype=float)
        for n, g in sub.groupby("N"):
            p = detrend(g, col, star.Dur * 60, False)
            if p is None:
                continue
            t, _z = p
            dt, reduced, edge = timing(p, shape, f.noise_ppm)
            alt = timing(p, shape, f.noise_ppm, degree=3)[0]
            slope = np.polyfit(t, g[col] / g[col].median() * 1e6, 1)[0]
            target = g.iloc[0]
            results.append(
                {
                    "N": n,
                    "quarter": target.quarter,
                    "photometry": col,
                    "listed": target.oc,
                    "nominal_sigma": target.err,
                    "refit": dt,
                    "cubic": alt,
                    "discrepancy": abs(dt - target.oc),
                    "variation": abs(alt - dt),
                    "out": target.Out,
                    "over": target.Over,
                    "span_ppm": abs(slope) * np.ptp(t),
                    "scatter": reduced,
                    "edge": edge,
                    "quality_nearby": sum(
                        (flags.N == n) & (abs(flags.offset) < star.Dur * 30 + 15)
                    ),
                }
            )
    a = pd.DataFrame(results)
    a.to_csv(ROOT / "all_1312b.csv", index=False, float_format="%.10g")
    for col in ("sap", "pdc"):
        t = a[a.photometry == col]
        print(col, len(t), t.edge.sum())
        for n in (25, 158):
            ref = t[t.N == n].iloc[0]
            print(
                n,
                {
                    key: (round(ref[key], 2), int((t[key] >= ref[key]).sum()))
                    for key in ("discrepancy", "span_ppm", "variation", "scatter")
                },
            )
        print(t.groupby("quarter").size().to_dict())


if __name__ == "__main__":
    audit()
