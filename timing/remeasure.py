"""Refit event times from long-cadence flux without Holczer's fitted timing shifts."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from controls import LC_MIN
from search import ROOT, SPLIT, Windows, mad, sample
from sources import shared_path, tables


def trap(t, duration, ingress):
    """Trapezoid of unit depth integrated over a Kepler long cadence."""
    a = 0.5 * duration
    b = duration * ingress

    def primitive(x):
        return (
            np.maximum(x + a, 0) ** 2
            - np.maximum(x + a - b, 0) ** 2
            - np.maximum(x - a + b, 0) ** 2
            + np.maximum(x - a, 0) ** 2
        ) / (2 * b)

    return (primitive(t + LC_MIN / 2) - primitive(t - LC_MIN / 2)) / LC_MIN


def companion_deficit(df, other):
    total = np.zeros(len(df))
    for planet in other.itertuples():
        t = df.tn.to_numpy() + 67 + df.offset.to_numpy() / 1440
        dt = (
            (t - planet.koi_time0bk + planet.koi_period / 2) % planet.koi_period
            - planet.koi_period / 2
        ) * 1440
        total += planet.koi_depth * trap(dt, 60 * planet.koi_duration, 0.15)
    return total


def detrend(d, col, duration, correct):
    # Return positive transit deficits in ppm relative to an out-of-transit line.
    t = d.offset.to_numpy()
    flux = d[col].to_numpy()
    if correct:
        flux = flux / (1 - 1.0e-6 * d.other.to_numpy())
    out = np.abs(t) > 0.81 * duration
    if min((t < -0.81 * duration).sum(), (t > 0.81 * duration).sum()) < 2:
        return None
    if np.sum(abs(t) < 0.66 * duration) < 2:
        return None
    X = np.column_stack([np.ones(len(t)), t / duration])
    base = np.linalg.lstsq(X[out], flux[out], rcond=None)[0]
    return t, 1.0e6 * (1 - flux / (X @ base))


def shape_fit(data, ref, duration, depth):
    t, z = np.hstack(
        [v for n, v in data.items() if not any(abs(n - x) <= 11 for x in ref)]
    )
    fscale = max(mad(z[abs(t) > 0.81 * duration]), 1.0)

    def resid(p):
        dep, dur, ing, epoch = p
        return dep * trap(t - epoch, dur, ing) - z

    start = np.array([depth, duration, 0.2, 0])
    result = least_squares(
        resid,
        start,
        bounds=(
            [0.2 * depth, 0.55 * duration, 0.03, -0.15 * duration],
            [2 * depth, 1.45 * duration, 0.49, 0.15 * duration],
        ),
        loss="soft_l1",
        f_scale=fscale,
        x_scale="jac",
    )
    assert result.success
    return result.x, fscale


def timing(pair, shape, sigma, degree=1, span=1.16):
    """Use a global shape and profile over a free constant and local slope."""
    dep, dur, ing, _epoch = shape
    t, z = pair
    X = np.column_stack([(t / dur) ** j for j in range(degree + 1)])
    Q = np.linalg.qr(X, mode="reduced")[0]
    grid = np.linspace(-span * dur, span * dur, 1001)
    diff = z[:, None] - dep * trap(t[:, None] - grid[None, :], dur, ing)
    diff -= Q @ (Q.T @ diff)
    chi = np.sum((diff / sigma) ** 2, axis=0)
    i = np.argmin(chi)
    best = grid[i]
    if 0 < i < len(grid) - 1:
        den = chi[i - 1] + chi[i + 1] - 2 * chi[i]
        if den > 1.0e-10:
            best += (grid[1] - grid[0]) * 0.5 * (chi[i - 1] - chi[i + 1]) / den
    return (
        best,
        float(chi[i] / (len(t) - degree - 2)),
        int(i == 0 or i == len(grid) - 1),
    )


def check():
    light = pd.read_csv(ROOT / "snippets.csv.gz")
    rank = pd.read_csv(ROOT / "ranked.csv").set_index("KOI")
    koi = pd.read_csv(shared_path("koi.csv.gz"))
    events, meta = tables()
    fits, epochs = [], []
    for k, sub in light.groupby("KOI"):
        m = meta.loc[k]
        other = koi[
            (koi.kepid == m.KIC)
            & (koi.kepoi_name.str[1:].astype(float) != k)
            & (koi.koi_disposition == "CONFIRMED")
        ]
        ref = [int(rank.at[k, label + "_N"]) for label in ("a", "b")]
        raw = events[events.KOI == k]
        sub = sub.merge(raw[["N", "tn"]], on="N", how="left")
        sub["other"] = companion_deficit(sub, other)
        clean = sample(raw)
        dur = m.Dur * 60
        for col in ("sap", "pdc"):
            for correct in [False, True] if len(other) else [False]:
                data = {
                    n: p
                    for n, d in sub.groupby("N")
                    if (p := detrend(d, col, dur, correct)) is not None
                }
                shape, noise = shape_fit(data, ref, dur, m.Depth)
                for half, n0 in enumerate(ref):
                    subset = clean[clean.tn.ge(SPLIT) == bool(half)].copy()
                    exact = subset[abs(subset.N - n0) <= 11].copy()
                    offsets = {}
                    for row in exact.itertuples():
                        if row.N not in data:
                            continue
                        dt, red, edge = timing(data[row.N], shape, noise)
                        offsets[row.N] = dt
                        epochs.append(
                            {
                                "KOI": k,
                                "half": half,
                                "photometry": col,
                                "correct_other": correct,
                                "N": row.N,
                                "centered": row.N - n0,
                                "tn": row.tn,
                                "listed": row.oc,
                                "fitted": dt,
                                "sigma": row.sigma,
                                "reduced_chi2": red,
                                "grid_edge": edge,
                                "other_peak_ppm": sub.loc[
                                    sub.N == row.N, "other"
                                ].max(),
                            }
                        )
                    # Keep original error weights; the timing extractor is the tested change.
                    subset.loc[subset.N.isin(offsets), "oc"] = subset.N.map(offsets)
                    subset = subset[(abs(subset.N - n0) > 11) | subset.N.isin(offsets)]
                    w = Windows(subset)
                    stats = (
                        w.score(details=True) if w.count else pd.DataFrame({"N": []})
                    )
                    test = stats[stats.N == n0]
                    vals = test.iloc[0].to_dict() if len(test) else {}
                    fits.append(
                        dict(
                            KOI=k,
                            half=half,
                            photometry=col,
                            correct_other=correct,
                            center=n0,
                            wing_and_core=len(offsets),
                            admissible=bool(len(test)),
                            shape_ppm=shape[0],
                            duration_min=shape[1],
                            ingress_fraction=shape[2],
                            shape_epoch=shape[3],
                            noise_ppm=noise,
                            **vals,
                        )
                    )
    out = pd.DataFrame(fits)
    out.to_csv(ROOT / "rechecked.csv", index=False, float_format="%.10g")
    pd.DataFrame(epochs).to_csv(ROOT / "retimed.csv", index=False, float_format="%.10g")
    print(
        out[
            [
                "KOI",
                "half",
                "photometry",
                "correct_other",
                "wing_and_core",
                "shape_ppm",
                "duration_min",
                "score",
                "amplitude",
                "q_step",
                "q_return",
                "q_wings",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    check()
