"""Build the compact audit products without flux, cadence timestamps or rankings."""

import numpy as np
import pandas as pd

from eccentric import stress
from inputs import save
from propagate import compute, line


def crosscheck(library):
    rows = []
    for name, (n, y, err) in library.items():
        if len(n) < 9:
            continue
        targets = np.flatnonzero((np.diff(n)[:-1] <= 2.5) & (np.diff(n)[1:] <= 2.5)) + 1
        if not len(targets):
            continue
        # The central measurement is omitted from its prediction. Error floors
        # and the full-mission catalog ephemeris are shared.
        d = abs(n[targets, None] - n)
        idx = np.argsort(d, kind="stable", axis=1)[:, 1:9]
        pred, _, sigma, _ = line(n[idx] - n[targets, None], y[idx], err[idx])
        delta = y[targets] - pred
        scaled = delta / np.hypot(sigma, err[targets])
        rows.append(
            pd.DataFrame(
                {
                    "kepoi_name": name,
                    "residual": abs(delta),
                    "scaled": abs(scaled),
                    "outside": abs(scaled) > 2,
                }
            )
        )
    q = pd.concat(rows)
    summary = q.groupby("kepoi_name").agg(
        n=("residual", "size"),
        median_abs_min=("residual", "median"),
        median_abs_scaled=("scaled", "median"),
        outside_two=("outside", "mean"),
    )
    save(summary.reset_index(), "held_out.csv")
    print(
        "Omitted transits",
        len(q),
        q.median(numeric_only=True).to_dict(),
        "outside 2",
        q.outside.mean(),
    )


def summarize(label, v, columns):
    results = []
    for key in columns:
        q = v.dropna(subset=[key])
        if q.empty:
            continue
        agg = q.groupby("direction")[key].mean()
        results.append(
            {
                "sample": label,
                "measure": key,
                "n": len(q),
                "directions": len(agg),
                "stars": q.kic.nunique(),
                "opportunity_mean": q[key].mean(),
                "direction_mean": agg.mean(),
                "direction_median": agg.median(),
                "star_mean": agg.groupby(q.groupby("direction").kic.first())
                .mean()
                .mean(),
            }
        )
    return results


def report(s, x, z, e):
    h = x[x.early].copy()
    later = x[~x.early].copy()
    assert h.index.equals(e.index)
    h = h.join(e.drop(columns=["direction", "quarter"]))
    a = s[["kic", "src", "dst", "origin", "destination", "p", "q"]].copy()
    a["amplification"] = (a.q + a.p) / abs(a.p - a.q)
    for label, v in [("early", h), ("late", later)]:
        g = v.groupby("direction")
        a[label + "_nominal"] = g.size()
        a[label + "_box_pass"] = g.catalog_ok.mean()
        a[label + "_formal_p95_min"] = g.catalog_sigma.quantile(0.95)
    g = z.groupby("direction")
    a["supported"] = g.size().reindex(a.index, fill_value=0)
    a["quarters"] = g.quarter.nunique().reindex(a.index, fill_value=0)
    a["coverage"] = a.supported / a.early_nominal
    a["median_max_min"] = g.smooth_max.median()
    a["median_sigma_min"] = g.smooth_sigma.median()
    a["p95_max_min"] = g.smooth_max.quantile(0.95)
    for key in [
        "safe",
        "smooth_miss",
        "smooth_noise_miss",
        "raw_miss",
        "raw_noise_miss",
        "split_miss",
        "split_noise_miss",
        "sloped_miss",
    ]:
        a[key] = g[key].mean()
    a["coverage_cut"] = (a.supported >= 8) & (a.quarters >= 3) & (a.coverage >= 2 / 3)
    a["precise"] = (
        a.coverage_cut
        & (a.safe >= 0.9)
        & (a.early_box_pass >= 0.9)
        & (a.late_box_pass >= 0.9)
    )
    for key in ["e001_miss", "e01_miss", "angle01_miss"]:
        a[key] = h.groupby("direction")[key].mean()
    save(a, "directions.csv")
    good = a[a.precise].sort_values(["median_sigma_min", "kic", "src", "dst"])
    save(good, "precise.csv")
    table = []
    catalog = [
        "catalog_ok",
        "catalog_sigma_noise_miss",
        "catalog_anticorrelation_noise_miss",
    ]
    stress_cols = [
        "e001_miss",
        "e001_aligned",
        "e01_miss",
        "e01_aligned",
        "angle01_miss",
    ]
    measured = [
        "raw_miss",
        "raw_noise_miss",
        "smooth_miss",
        "smooth_noise_miss",
        "smooth_miss_no_light",
        "sloped_miss",
        "split_miss",
        "split_noise_miss",
        "safe",
    ]
    table += summarize("early", h, catalog + stress_cols)
    table += summarize("late", later, catalog)
    table += summarize("supported", z, measured)
    table += summarize(
        "coverage_cut", z[z.direction.isin(a.index[a.coverage_cut])], measured
    )
    table += summarize("precise", z[z.direction.isin(good.index)], measured)
    table += summarize("precise_geometry", h[h.direction.isin(good.index)], stress_cols)
    for lo, hi in [(0, 2), (2, 4), (4, 8), (8, np.inf)]:
        k = a.index[(a.amplification > lo) & (a.amplification <= hi)]
        table += summarize(f"amplification_{lo}_{hi}", z[z.direction.isin(k)], measured)
    table = pd.DataFrame(table)
    save(table, "summary.csv")
    cols = [
        "kic",
        "src",
        "dst",
        "origin",
        "destination",
        "quarter",
        "departure",
        "arrival",
        "p",
        "q",
        "a",
        "b",
        "smooth0",
        "smooth1",
        "raw0",
        "raw1",
        "smooth_sigma",
        "light_departure",
        "light_arrival",
        "smooth_departure",
        "smooth_arrival",
        "even_departure",
        "odd_departure",
        "duration_change",
        "smooth_miss",
        "split_miss",
        "safe",
    ]
    cases = z[
        z.origin.isin(["Kepler-9 b", "Kepler-11 b", "Kepler-210 b"])
        & z.destination.isin(["Kepler-9 c", "Kepler-11 c", "Kepler-210 c"])
    ]
    save(cases[cols], "examples.csv")
    values = []
    for name, group in [("early", h), ("late", later), ("supported", z)]:
        for column in [
            "light_max",
            "light_differential",
            "catalog_sigma",
            "catalog_anticorrelation",
            "duration_sigma",
            "smooth_max",
            "raw_max",
            "duration_change",
            "smooth_sigma",
        ]:
            if column not in group:
                continue
            u = group[column].abs()
            values.append(
                {
                    "sample": name,
                    "measure": column,
                    "median_abs_min": u.median(),
                    "p95_abs_min": u.quantile(0.95),
                    "p99_abs_min": u.quantile(0.99),
                    "max_abs_min": u.max(),
                }
            )
    save(pd.DataFrame(values), "scale.csv")
    print("Precise", len(good), "directions", good.kic.nunique(), "stars")
    print("Coverage cut", a.coverage_cut.sum(), "directions")
    print(
        table[table["sample"].isin(["early", "supported", "precise_geometry"])]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    s, x, z, lib = compute()
    crosscheck(lib)
    e = stress(x)
    report(s, x, z, e)
