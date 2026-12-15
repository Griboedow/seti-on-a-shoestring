"""Alias, detector, reference-star and inter-season checks for the 2010 measurements."""

import numpy as np
import pandas as pd

from orbit import F, harmonics, polar
from retrieve import ROOT
from wise import RUNS, SEED, fit, series, summarize, visit


def models(t, d):
    x = d.x.to_numpy()
    y = d.y.to_numpy()
    u = x / np.mean(x) - 1
    v = y / np.mean(y) - 1
    base = np.ones((len(d), 1))
    first = harmonics(t, F)
    # The frame number identifies the strip. A second exposure can occur at a frame boundary.
    designs = {
        "flat": base,
        "linear": np.column_stack([base, t - t.mean()]),
        "detector": np.column_stack([base, u, v]),
        "detector_quad": np.column_stack([base, u, v, u * u, v * v, u * v]),
        "subpixel": np.column_stack(
            [
                base,
                np.cos(2 * np.pi * x),
                np.sin(2 * np.pi * x),
                np.cos(2 * np.pi * y),
                np.sin(2 * np.pi * y),
            ]
        ),
        "strip": np.column_stack(
            [base, (d.frame_num.to_numpy() > np.median(d.frame_num)).astype(float)]
        ),
    }
    for label, f in [
        ("orbit", F),
        ("twice", 2 * F),
        ("daily", 1),
        ("minus1", F - 1),
        ("plus1", F + 1),
        ("scan_minus", 1 / 0.066155 - F),
        ("scan_plus", 1 / 0.066155 + F),
        ("minus_gap", F - 1 / 191.7),
        ("plus_gap", F + 1 / 191.7),
    ]:
        designs[label] = np.column_stack([base, harmonics(t, f)])
    designs["orbit_and_xy"] = np.column_stack([base, u, v, first])
    designs["orbit_and_daily"] = np.column_stack([base, harmonics(t, 1), first])
    designs["orbit_both"] = np.column_stack([base, harmonics(t, F, 2)])
    return designs


def comparison(X, y, e):
    A = X / e[:, None]
    z = y / e
    H = A @ np.linalg.pinv(A)
    h = np.diag(H)
    r = z - H @ z
    mse = np.mean((r / np.maximum(1.0 - h, 1.0e-9)) ** 2)
    return (
        float(np.sum(r * r)),
        float(np.sqrt(mse)),
        np.linalg.lstsq(A, z, rcond=None)[0],
    )


def shuffle(t, y, e, seed):
    # Shuffle complete (flux,error) pairs against fixed phases.
    X = harmonics(t)
    rng = np.random.default_rng(seed)
    n = 19999
    perm = np.argsort(rng.random((n, len(t))), axis=1)
    weights = 1 / e[perm] ** 2
    mu = np.average(y, weights=e**-2)
    chi0 = np.sum(((y - mu) / e) ** 2)
    Y = y[perm] - mu
    Z = X[None, :, :] - ((weights @ X) / weights.sum(axis=1, keepdims=True))[:, None, :]
    cov = np.einsum("bi,bij,bik->bjk", weights, Z, Z)
    cross = np.einsum("bi,bi,bij->bj", weights, Y, Z)
    beta = np.linalg.solve(cov, cross[:, :, None])[:, :, 0]
    q = (cross * beta).sum(axis=1) / chi0
    _, _, rss, flat = fit(t, y, e)
    return np.count_nonzero(q >= 1 - rss / flat), n


def sensitivity(d, run, band):
    v = visit(d[d.quality])
    t, y, e = series(v)
    tests = []
    designs = models(t, v)
    for name, X in designs.items():
        rss, cv, b = comparison(X, y, e)
        if name in ("flat", "linear", "detector", "detector_quad", "strip", "subpixel"):
            a, p = np.nan, np.nan
        elif name == "orbit_both":
            a, p = polar(*b[1:3])
        else:
            a, p = polar(*b[-2:])
        tests.append(
            {
                "run": run,
                "band": band,
                "model": name,
                "chi2": rss,
                "loo_wrms": cv,
                "frac": a / b[0],
                "peak": p,
            }
        )
    summarize(v)
    n, trials = shuffle(t, y, e, SEED + band + 100 * (run == "three"))
    jacks = [summarize(v.drop(index=i)) for i in v.index]
    # One row per distinct scan. Refit after relaxing only the profile quality cut.
    all_frames = summarize(visit(d))
    b, _cov, _, _ = fit(t, y, e, order=2)
    harmonic2 = polar(*b[-2:])[0] / b[0]
    bias2 = np.average(y, weights=e**-2) / b[0] - 1
    # Aperture magnitudes may be flagged. Treat this as a sensitivity check only.
    caps = []
    for j in (1, 2):
        aperture = d[d.quality & d[f"mag_{j}"].notna()].copy()
        aperture["relative"] = 10 ** (-0.4 * (aperture[f"mag_{j}"] - 8))
        aperture["error"] = 1.0
        ap = summarize(visit(aperture)) if aperture.scan_id.nunique() >= 7 else {}
        caps.extend(
            [
                sum(aperture[f"flg_{j}"] == 0),
                ap.get("frac", np.nan),
                ap.get("peak", np.nan),
            ]
        )
    diag = {
        "run": run,
        "band": band,
        "trials": trials,
        "exceed": n,
        "permuted_p": (n + 1) / (trials + 1),
        "jack_min": min(q["frac"] for q in jacks),
        "jack_max": max(q["frac"] for q in jacks),
        "all_frames_frac": all_frames["frac"],
        "all_frames_peak": all_frames["peak"],
        "amp_2f": harmonic2,
        "bias_2terms": bias2,
        "max_sat": d.sat.max(),
        "ap1_good": caps[0],
        "ap1_frac": caps[1],
        "ap1_peak": caps[2],
        "ap2_good": caps[3],
        "ap2_frac": caps[4],
        "ap2_peak": caps[5],
    }
    return tests, diag


def predict(d):
    t1, y1, e1 = series(d[0])
    t2, y2, e2 = series(d[1])
    out = []
    for name, f in [
        ("orbit", F),
        ("daily", 1.0),
        ("minus1", F - 1),
        ("plus1", F + 1),
        ("twice", 2 * F),
        ("scan_minus", 1 / 0.066155 - F),
        ("scan_plus", 1 / 0.066155 + F),
        ("minus_gap", F - 1 / 191.7),
        ("plus_gap", F + 1 / 191.7),
    ]:
        b, _, _, _ = fit(t1, y1, e1, f)
        z = 1 + harmonics(t2, f) @ b[1:] / b[0]
        # Only the scale is refitted in the later campaign.
        norm = np.sum(y2 * z / e2**2) / np.sum((z / e2) ** 2)
        flat = np.average(y2, weights=e2**-2)
        chi = np.sum(((y2 - norm * z) / e2) ** 2)
        chiflat = np.sum(((y2 - flat) / e2) ** 2)
        out.append(
            {
                "model": name,
                "frequency": f,
                "pred_chi2": chi,
                "flat_chi2": chiflat,
                "pred_r2": 1 - chi / chiflat,
            }
        )
    return out


def common(d):
    # Compare scan-by-scan multiplicative changes against the five control stars.
    all_out = []
    for (run, band), g in d[d.quality].groupby(["run", "band"]):
        if band not in (2, 3) or (run == "three" and band == 3):
            continue
        groups = []
        for name, sub in g.groupby("source"):
            v = visit(sub)
            v["norm"] = v.relative / v.relative.median()
            groups.append(v)
        groups = pd.concat(groups)
        for name in sorted(groups.source.unique()):
            ctrl = (
                groups[(groups.source != name) & (groups.source != "LHS1817")]
                .groupby("scan_id")
                .norm.agg(["median", "size"])
            )
            star = groups[groups.source == name].merge(ctrl, on="scan_id")
            star = star[star["size"] >= 2].copy()
            if len(star) < 7:
                continue
            star["relative"] /= star["median"]
            star["error"] /= star["median"]
            all_out.append(dict(run=run, band=band, source=name, **summarize(star)))
    return pd.DataFrame(all_out)


def ratio(d):
    out = []
    for run in RUNS:
        ref = visit(d[(d.band == 2) & (d.run == run) & d.quality]).set_index("scan_id")
        for band in (3, 4) if run == "four" else (3,):
            a = visit(d[(d.band == band) & (d.run == run) & d.quality]).set_index(
                "scan_id"
            )
            ref2 = ref.loc[a.index]
            value = a.relative / ref2.relative
            a["error"] = np.hypot(
                a.error / ref2.relative, value * ref2.error / ref2.relative
            )
            a["relative"] = value
            r = summarize(a)
            out.append(dict(run=run, band=band, **r))
    return pd.DataFrame(out)


def main():
    data = pd.read_csv(ROOT / "wise.csv", dtype={"scan_id": str})
    d = data[data.source == "LHS1817"]
    tests = []
    diags = []
    for (run, band), g in d.groupby(["run", "band"]):
        rows, s = sensitivity(g, run, band)
        tests.extend(rows)
        diags.append(s)
    diag = pd.DataFrame(diags)
    diag.to_csv(ROOT / "sensitivity.csv", index=False, float_format="%.10g")
    tests = pd.DataFrame(tests)
    tests.to_csv(ROOT / "alternatives.csv", index=False, float_format="%.10g")
    refs = common(data)
    refs.to_csv(ROOT / "differential.csv", index=False, float_format="%.10g")
    colors = ratio(d)
    colors.to_csv(ROOT / "color_change.csv", index=False, float_format="%.10g")
    rows = []
    for band in (2, 3):
        targets = [
            visit(d[(d.run == run) & (d.band == band) & d.quality]) for run in RUNS
        ]
        for x in predict(targets):
            rows.append(dict(band=band, **x))
    future = pd.DataFrame(rows)
    future.to_csv(ROOT / "prediction.csv", index=False, float_format="%.10g")
    print(diag.round(4).to_string(index=False))
    print(
        tests[tests.band >= 2]
        .pivot(index="model", columns=["run", "band"], values="loo_wrms")
        .round(3)
    )
    print(future.round(3).to_string(index=False))
    print(
        refs[refs.source == "LHS1817"][
            ["run", "band", "n", "frac", "frac_err", "peak", "r2"]
        ]
        .round(4)
        .to_string(index=False)
    )
    print(
        colors[["run", "band", "mean", "frac", "frac_err", "peak", "r2"]]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
