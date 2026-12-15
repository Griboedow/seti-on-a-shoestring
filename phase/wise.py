"""WISE single-exposure orbital photometry, preserving subthreshold W4 flux."""
# The empirical comparison uses the K-normalized colors of 35 local M stars.
# Use the archived summary from the independent color search.

import numpy as np
import pandas as pd

from orbit import DEC, RA, F, bjds, harmonics, phase, phase_err, polar
from retrieve import COORDS, CRYO, NAMES, NEO, ROOT, SCRATCH

PHOT = {2: 7.84, 3: 7.711, 4: 7.541}
RUNS = ("four", "three")
SEED = 18172010


def read(path):
    d = pd.read_csv(
        SCRATCH / path,
        dtype={"scan_id": str, "cc_flags": str, "moon_masked": str, "ph_qual": str},
    )
    d["bjd"] = bjds(d.mjd.values)
    d["phase"] = phase(d.bjd)
    d["phase_sigma"] = phase_err(d.bjd)
    return d


def dist(d, i):
    a, b = COORDS[i]
    if i == 0:
        t = (d.mjd - 57388) / 365.25
        return np.hypot(
            (d.ra - RA) * 3600 * np.cos(np.deg2rad(DEC)) - 0.290189 * t,
            (d.dec - DEC) * 3600 + 0.788782 * t,
        )
    return np.hypot((d.ra - a) * 3600 * np.cos(np.deg2rad(b)), (d.dec - b) * 3600)


def extract():
    all_data = []
    for run, table in zip(RUNS, CRYO):
        d = read(f"{table}_field.csv")
        for band in range(1, 5 if run == "four" else 4):
            w = f"w{band}"
            usable = (d[w + "snr"] > 3) & d[w + "mpro"].notna() & (d[w + "flux"] > 0)
            zpt = np.median(
                d.loc[usable, w + "mpro"] + 2.5 * np.log10(d.loc[usable, w + "flux"])
            )
            marker = d[
                [
                    "scan_id",
                    "frame_num",
                    "mjd",
                    "bjd",
                    "phase",
                    "phase_sigma",
                    "qual_frame",
                    "cc_flags",
                    "ph_qual",
                ]
            ].copy()
            marker["run"] = run
            marker["band"] = band
            marker["zero"] = zpt
            for col in (
                "flux",
                "sigflux",
                "mpro",
                "sigmpro",
                "rchi2",
                "sat",
                "x",
                "y",
                "mag_1",
                "mag_2",
                "flg_1",
                "flg_2",
                "snr",
            ):
                marker[col] = d[w + col]
            marker["relative"] = 10 ** (0.4 * (PHOT.get(band, 8.0) - zpt)) * marker.flux
            marker["error"] = 10 ** (0.4 * (PHOT.get(band, 8.0) - zpt)) * marker.sigflux
            marker["quality"] = (
                (d.qual_frame > 0)
                & (d.sso_flg == 0)
                & (d.cc_flags.str[band - 1] == "0")
                & (d.moon_masked.str[band - 1] == "0")
                & (marker.rchi2 <= 5)
                & (marker.sigflux > 0)
                & marker.flux.notna()
            )
            for i, name in enumerate(NAMES):
                offset = dist(d, i)
                sub = marker[offset < 1.5].copy()
                sub["source"] = name
                sub["offset"] = offset[offset < 1.5]
                all_data.append(sub)
    all_data = pd.concat(all_data).sort_values(["run", "source", "band", "mjd"])
    all_data.to_csv(ROOT / "wise.csv", index=False, float_format="%.13g")
    return all_data


def visit(d):
    # A rare second frame in a scan is about 11 s away. Count the scan once.
    data = []
    for key, g in d.groupby("scan_id"):
        a = g.iloc[0].copy()
        weight = g.error.to_numpy() ** -2
        for k in ("mjd", "bjd", "x", "y", "relative"):
            if k in g:
                a[k] = np.average(g[k], weights=weight)
        a["error"] = 1 / np.sqrt(weight.sum())
        a["nframes"] = len(g)
        data.append(a)
    out = pd.DataFrame(data).sort_values("mjd").reset_index(drop=True)
    out["phase"] = phase(out.bjd)
    return out


def fit(t, y, e, freq=F, order=1, nuisance=None):
    if nuisance is None:
        nuisance = np.ones((len(t), 1))
    X = np.column_stack([nuisance, harmonics(t, freq, order)])
    A = X / e[:, None]
    z = y / e
    inv = np.linalg.inv(A.T @ A)
    b = inv @ (A.T @ z)
    resid = y - X @ b
    chi = np.sum((resid / e) ** 2)
    null = np.linalg.lstsq(A[:, : nuisance.shape[1]], z, rcond=None)[0]
    chi0 = np.sum((z - A[:, : nuisance.shape[1]] @ null) ** 2)
    return b, inv * max(1.0, chi / (len(t) - len(b))), chi, chi0


def series(d):
    return d.bjd.to_numpy(), d.relative.to_numpy(), d.error.to_numpy()


def summarize(d):
    t, y, e = series(d)
    b, cov, chi, chi0 = fit(t, y, e)
    v, a, s = b
    amp, peak = polar(a, s)
    g_amp = np.array([-amp / v**2, a / v / amp, s / v / amp])
    g_phase = np.array([0.0, -s, a]) / (2 * np.pi * amp**2)
    z = np.exp(2j * np.pi * phase(t))
    window = abs(np.average(z, weights=e**-2))
    peakgap = np.diff(np.r_[np.sort(phase(t)), np.min(phase(t)) + 1]).max()
    return {
        "n": len(t),
        "mean": v,
        "mean_error": np.sqrt(cov[0, 0]),
        "cos": a,
        "sin": s,
        "frac": amp / v,
        "frac_err": np.sqrt(g_amp @ cov @ g_amp),
        "peak": peak,
        "fit_peak_err": np.sqrt(g_phase @ cov @ g_phase),
        "ephemeris_sigma": max(phase_err(t)),
        "span_days": np.ptp(t),
        "gap": peakgap,
        "chi2": chi,
        "chi2_flat": chi0,
        "redchi": chi / (len(t) - 3),
        "r2": 1 - chi / chi0,
        "sample_bias": np.average(y, weights=e**-2) / v - 1,
        "max_phase_bias": window * amp / v,
        "window": window,
        "minimum": v - amp,
        "maximum": v + amp,
    }


def neowise():
    rows = []
    stats = []
    for i in range(3):
        data = read(f"{NEO}_{i}.csv")
        data["offset"] = dist(data, i)
        data = (
            data[(data.offset < 1.5) & (data.qual_frame > 0) & (data.sso_flg == 0)]
            .sort_values("mjd")
            .copy()
        )
        data["season"] = np.cumsum(np.r_[1, np.diff(data.mjd) > 10])
        for band in (1, 2):
            w = f"w{band}"
            clean = (
                (data.cc_flags.str[band - 1] == "0")
                & data[w + "sigmpro"].gt(0)
                & (data[w + "rchi2"] < 10)
                & (data.moon_masked.str[band - 1] == "0")
            )
            a = data[clean].copy()
            a["relative"] = 10 ** (-0.4 * (a[w + "mpro"] - PHOT.get(band, 8.0)))
            a["error"] = np.log(10) * 0.4 * a.relative * a[w + "sigmpro"]
            a["source"] = NAMES[i]
            a["band"] = band
            rows.append(
                a[
                    [
                        "source",
                        "season",
                        "band",
                        "scan_id",
                        "frame_num",
                        "mjd",
                        "bjd",
                        "phase",
                        "phase_sigma",
                        "offset",
                        "relative",
                        "error",
                    ]
                ]
            )
            for season, g in a.groupby("season"):
                d = visit(g)
                if len(d) < 7:
                    continue
                info = summarize(d)
                b, _cov, _, _ = fit(*series(d), order=2)
                amp2, peak2 = polar(*b[-2:])
                stats.append(
                    dict(
                        source=NAMES[i],
                        season=season,
                        band=band,
                        mjd=g.mjd.mean(),
                        n_frames=len(g),
                        second=amp2 / b[0],
                        phase_second=peak2 / 2,
                        **info,
                    )
                )
    pd.concat(rows).to_csv(ROOT / "neowise.csv", index=False, float_format="%.13g")
    stats = pd.DataFrame(stats)
    stats.to_csv(ROOT / "seasons.csv", index=False, float_format="%.10g")
    print(
        stats.groupby(["source", "band"])
        .agg(
            {
                "season": "size",
                "n_frames": "sum",
                "n": "sum",
                "frac": ["median", "max"],
                "second": "median",
            }
        )
        .round(4)
    )


def main():
    d = extract()
    rows = []
    for (run, name, band), g in d[d.quality].groupby(["run", "source", "band"]):
        v = visit(g)
        if len(v) < 7:
            continue
        rows.append(
            dict(run=run, source=name, band=band, n_frames=len(g), **summarize(v))
        )
    stats = pd.DataFrame(rows)
    stats.to_csv(ROOT / "harmonics.csv", index=False, float_format="%.10g")
    print(
        stats[stats.source == "LHS1817"][
            [
                "run",
                "band",
                "n_frames",
                "n",
                "mean",
                "mean_error",
                "frac",
                "frac_err",
                "peak",
                "fit_peak_err",
                "gap",
                "redchi",
                "r2",
                "sample_bias",
                "max_phase_bias",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print(
        stats[(stats.band.isin([2, 3])) & (stats.source != "LHS1817")]
        .groupby(["run", "band"])
        .frac.agg(["min", "median", "max"])
    )
    neowise()


if __name__ == "__main__":
    main()
