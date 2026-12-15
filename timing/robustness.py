"""Extraction sensitivity and controls based on measured timing flags and ephemerides."""

import numpy as np
import pandas as pd

from remeasure import (
    ROOT,
    SPLIT,
    Windows,
    companion_deficit,
    detrend,
    sample,
    shared_path,
    tables,
    timing,
)


def variations():
    st = pd.read_csv(ROOT / "ranked.csv").set_index("KOI")
    fits = pd.read_csv(ROOT / "rechecked.csv")
    light = pd.read_csv(ROOT / "snippets.csv.gz")
    flagged = pd.read_csv(ROOT / "quality.csv")
    koi = pd.read_csv(shared_path("koi.csv.gz"))
    events, meta = tables()
    out = []
    for k in (2675.01, 3246.01):
        m = meta.loc[k]
        other = koi[
            (koi.kepid == m.KIC)
            & (koi.kepoi_name.str[1:].astype(float) != k)
            & (koi.koi_disposition == "CONFIRMED")
        ]
        raw = events[events.KOI == k]
        group = light[light.KOI == k]
        accepted = sample(raw)
        for relaxed in [False, True] if k == 2675.01 else [False]:
            sub = group.copy()
            if relaxed:
                restore = flagged[(flagged.quality.to_numpy(int) & ~(8192 + 128)) == 0]
                sub = pd.concat([sub, restore]).sort_values(["N", "offset"])
            sub = sub.merge(raw[["N", "tn"]], on="N")
            sub["other"] = companion_deficit(sub, other)
            for col in ("sap", "pdc"):
                for corr in [False, True] if len(other) else [False]:
                    info = fits[
                        (fits.KOI == k)
                        & (fits.photometry == col)
                        & (fits.correct_other == corr)
                    ].iloc[0]
                    shape = info[
                        ["shape_ppm", "duration_min", "ingress_fraction", "shape_epoch"]
                    ].to_numpy(dtype=float)
                    for half, label in enumerate(("a", "b")):
                        n0 = int(st.at[k, label + "_N"])
                        subset = accepted[accepted.tn.ge(SPLIT) == bool(half)].copy()
                        rows = sub[(sub.N - n0).abs() <= 11]
                        data = {
                            n: p
                            for n, d in rows.groupby("N")
                            if (p := detrend(d, col, 60 * m.Dur, corr)) is not None
                        }
                        for degree in [1, 2, 3] if k == 2675.01 else [1]:
                            span = 1.16 if k == 2675.01 else 1.65
                            estimates = {
                                n: timing(pair, shape, info.noise_ppm, degree, span)
                                for n, pair in data.items()
                            }
                            shift = {n: v[0] for n, v in estimates.items()}
                            d = subset[
                                (abs(subset.N - n0) > 11) | subset.N.isin(shift)
                            ].copy()
                            d.loc[d.N.isin(shift), "oc"] = d.N.map(shift)
                            fit = Windows(d).score(details=True)
                            row = fit[fit.N == n0].iloc[0]
                            out.append(
                                {
                                    "KOI": k,
                                    "half": half,
                                    "photometry": col,
                                    "correct_other": corr,
                                    "restore_cosmic": relaxed,
                                    "degree": degree,
                                    "grid_half_duration": span,
                                    "midpoint": shift[n0],
                                    "amplitude": row.amplitude,
                                    "score": row.score,
                                    "q_return": row.q_return,
                                    "q_wings": row.q_wings,
                                    "q_step": row.q_step,
                                    "edges": sum(v[2] for v in estimates.values()),
                                }
                            )
    alt = pd.DataFrame(out)
    alt.to_csv(ROOT / "sensitivity.csv", index=False, float_format="%.10g")
    print(
        alt.groupby(["KOI", "half", "degree"])
        .agg(
            {
                "amplitude": ["min", "max"],
                "score": ["min", "max"],
                "midpoint": ["min", "max"],
            }
        )
        .round(2)
        .to_string()
    )


def diagnostics():
    from search import population

    raw, meta = population()
    rows = []
    for k, (a, b) in raw.items():
        if meta.at[k, "SNR"] < 10 or meta.at[k, "koi_disposition"] != "CONFIRMED":
            continue
        row = {
            "KOI": k,
            "long_ttv": meta.at[k, "long_ttv"],
            "resonant_pair": meta.at[k, "resonant_pair"],
        }
        for allow in (True, False):
            pre = a.score(details=True)
            post = b.score(details=True)
            if not allow:
                pre = pre[~pre.center_flag]
                post = post[~post.center_flag]
            first = pre.loc[pre.score.abs().idxmax(), "score"] if len(pre) else 0
            second = max(0, (np.sign(first) * post.score).max()) if len(post) else 0
            prefix = "all" if allow else "unflagged_core"
            row[prefix + "_early"] = abs(first)
            row[prefix + "_late"] = second
            row[prefix + "_repeated"] = min(abs(first), second)
            row[prefix + "_windows"] = len(pre) + len(post)
        rows.append(row)
    diag = pd.DataFrame(rows)
    diag.to_csv(ROOT / "flags.csv", index=False, float_format="%.10g")
    print(
        diag.groupby("long_ttv")[
            ["all_early", "all_repeated", "unflagged_core_repeated"]
        ]
        .max()
        .round(3)
    )
    print(
        diag.nlargest(10, "unflagged_core_early")
        .nlargest(2, "unflagged_core_repeated")
        .round(3)
        .to_string(index=False)
    )
    print(diag[diag.KOI == 2675.01].round(3).to_string(index=False))
    print(
        "Eligible windows",
        diag[["all_windows", "unflagged_core_windows"]].sum().to_dict(),
    )


if __name__ == "__main__":
    variations()
    diagnostics()
