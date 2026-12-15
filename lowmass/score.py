"""Compare the fixed W3 forecasts to independently measured SPHEREx spectra."""

import sys

import numpy as np
import pandas as pd

from forecast import ROOT, SCR, TEMPS, calibration, trend

TAGS = {
    0.0: "none",
    301.7: "cool",
    346.4: "warm",
    400.0: "t400",
    450.0: "t450",
    500.0: "t500",
}
STARS = pd.read_csv(ROOT / "stars.csv", dtype={"source_id": str}).set_index("label")
COLORS = pd.read_csv(ROOT / "color_transfer.csv")
CAL = calibration()
RATIO = 10 ** (-0.4 * (STARS.k_m - STARS.k_m.twin))
WINDOWS = {
    "D6": (6, 4.45, 4.98),
    "edge": (6, 4.75, 4.98),
    "D5": (5, 3.90, 4.35),
    "D4": (4, 3.10, 3.75),
}


def mad(q):
    y = np.asarray(q, dtype=float)
    return 1.4826 * np.nanmedian(abs(y - np.nanmedian(y)))


def prepare(v):
    x = v.copy()
    x["epoch"] = np.select(
        [x.mjd < 61000, x.mjd < 61200], ["2025-II", "2026-I"], default="2026-II"
    )
    x["wave"] = x.pair_wave
    x["matching"] = (x.twin_wave - x.wave).abs() < 0.04
    x["use"] = x.pair_accepted & x.twin_accepted & x.matching
    x["comparison"] = x.twin_total * (x.twin_wave / x.wave) ** 2
    x["expected"] = x.comparison * (RATIO.target + RATIO.neighbor)
    x["excess"] = x.pair_total - x.expected
    x["target_excess"] = x.pair_main - x.comparison * RATIO.target
    x["neighbor_excess"] = x.pair_neighbor - x.comparison * RATIO.neighbor
    x["aperture_excess"] = x.pair_aperture - x.twin_aperture * (
        x.twin_wave / x.wave
    ) ** 2 * (RATIO.target + RATIO.neighbor)
    x["extra_fraction"] = x.excess / x.expected
    x["check_fraction"] = np.where(
        x.check_accepted & ((x.twin_wave - x.check_wave).abs() < 0.04),
        x.check_total / (x.twin_total * (x.twin_wave / x.check_wave) ** 2 * RATIO.check)
        - 1.0,
        np.nan,
    )
    x["check_excess"] = np.where(
        x.check_accepted & ((x.check_wave - x.wave).abs() < 0.04),
        x.pair_total
        - x.check_total
        * (x.check_wave / x.wave) ** 2
        * (RATIO.target + RATIO.neighbor)
        / RATIO.check,
        np.nan,
    )
    x["k_sigma"] = (
        x.comparison
        * np.log(10)
        / 2.5
        * np.sqrt(
            (STARS.k_msigcom.target * RATIO.target) ** 2
            + (STARS.k_msigcom.neighbor * RATIO.neighbor) ** 2
            + (STARS.k_msigcom.twin * (RATIO.target + RATIO.neighbor)) ** 2
        )
    )
    x["steep"] = x.pair_total - x.expected * (x.twin_wave / x.wave)
    x["flat"] = x.pair_total - x.expected * (x.wave / x.twin_wave)
    for model in ["gaia", "gaia_jk"]:
        for band in [1, 2]:
            c = COLORS.loc[(COLORS.model == model) & (COLORS.band == band)].set_index(
                "label"
            )["median"]
            adj = RATIO * 10 ** (0.4 * (c - c.twin))
            x.loc[(x.det == 4) == (band == 1), model] = x.pair_total - x.comparison * (
                adj.target + adj.neighbor
            )
    for temp, name in TAGS.items():
        x[name] = trend(x.wave.to_numpy(), temp, CAL)
    return x


def center(y):
    return float(y.median()) if y.notna().any() else np.nan


def summarize(x):
    rows = []
    models = []
    for group, mask in [
        ("dr1", x.release == "dr1"),
        ("qr3", x.release == "qr3"),
        ("2025-II", x.epoch == "2025-II"),
        ("2026-I", x.epoch == "2026-I"),
    ]:
        v = x[mask]
        for name, (det, lo, hi) in WINDOWS.items():
            raw = v[v.det == det]
            q = raw[raw.wave.between(lo, hi)]
            t = q[q.use].copy()
            if len(t) == 0:
                continue
            dirs = t.pair_neighbor_dx
            ispos = dirs >= 0
            stats = {
                "group": group,
                "window": name,
                "selected": len(raw),
                "in_window": len(q),
                "pair_pass": int(q.pair_accepted.sum()),
                "twin_pass": int(q.twin_accepted.sum()),
                "n": len(t),
                "mean_wave": t.wave.mean(),
                "min_wave": t.wave.min(),
                "max_wave": t.wave.max(),
                "days": t.mjd.astype(int).nunique(),
                "orientation_positive": int(ispos.sum()),
                "orientation_negative": int((~ispos).sum()),
                "n_aperture": t.aperture_excess.count(),
                "n_check": t.check_excess.count(),
                "offset_mad": mad(t.excess),
                "daily_median": t.groupby(t.mjd.astype(int)).excess.median().median(),
                "injection": (t.pair_recovered_mJy / t.pair_injected_mJy).median(),
                "mock_neighbor_bias": (
                    t.twin_mock_companion - t.twin_mock_added
                ).median(),
                "mock_neighbor_scatter": mad(t.twin_mock_companion - t.twin_mock_added),
                "mock_sum_bias": t.twin_mock_blend_error.median(),
                "mock_sum_scatter": mad(t.twin_mock_blend_error),
            }
            for col in [
                "expected",
                "excess",
                "extra_fraction",
                "target_excess",
                "neighbor_excess",
                "aperture_excess",
                "check_fraction",
                "check_excess",
                "k_sigma",
                "flat",
                "steep",
                "gaia",
                "gaia_jk",
                "cool",
                "warm",
            ]:
                stats[col] = center(t[col])
            stats["residual_warm"] = center(t.excess - t.warm)
            days = t.mjd.astype(int)
            if days.nunique() > 1:
                leave = [center(t.excess[days != d]) for d in days.unique()]
                stats.update(omit_day_min=min(leave), omit_day_max=max(leave))
            rows.append(stats)
            if name != "D6":
                continue
            base = v.loc[(v.det == 4) & v.use & v.wave.between(3.1, 3.75)]
            for temp in TEMPS:
                pred = TAGS[temp]
                alpha = center((base.pair_total - base[pred]) / base.expected)
                delta = t.excess - t[pred]
                med = center(delta)
                models.append(
                    {
                        "group": group,
                        "temperature_K": temp,
                        "n": len(t),
                        "primary_minimum_met": bool(len(t) >= 7),
                        "observed_mJy": center(t.excess),
                        "forecast_mJy": center(t[pred]),
                        "median_residual_mJy": med,
                        "fraction_positive": (delta > 0).mean(),
                        "residual_scatter_mJy": mad(delta),
                        "D4_samples": len(base),
                        "scale_from_D4": alpha,
                        "scaled_residual_mJy": center(delta - (alpha - 1) * t.expected),
                        "relative_scale_to_match": center(
                            (t.pair_total - t[pred]) / t.expected
                        ),
                    }
                )
    return pd.DataFrame(rows), pd.DataFrame(models)


def main():
    loc = SCR if "--preview" in sys.argv else ROOT
    name = "preview.csv" if loc == SCR else "photometry.csv"
    v = prepare(pd.read_csv(loc / name))
    numbers, models = summarize(v)
    for key, q in [
        (
            "paired",
            v[
                [
                    "key",
                    "release",
                    "epoch",
                    "det",
                    "mjd",
                    "wave",
                    "use",
                    "expected",
                    "excess",
                    "target_excess",
                    "neighbor_excess",
                    "aperture_excess",
                    "check_excess",
                    "k_sigma",
                    "cool",
                    "warm",
                ]
            ],
        ),
        ("summary", numbers),
        ("models", models),
    ]:
        q.to_csv(
            loc / (key + ".csv"), index=False, float_format="%.10g", lineterminator="\n"
        )
    print(
        numbers[
            [
                "group",
                "window",
                "n",
                "excess",
                "offset_mad",
                "expected",
                "aperture_excess",
                "target_excess",
                "neighbor_excess",
                "check_excess",
                "gaia",
                "warm",
                "residual_warm",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    if len(models):
        print(models[models.temperature_K == 346.4].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
