"""Audit the two Fomalhaut hypotheses with a free stationary spectrum per scan.

Local-only. Read the original 15-row cutouts and the precomputed forecast.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import correlate1d, uniform_filter1d
from scipy.special import ndtr

OUT = Path(__file__).resolve().parent
DIR = OUT.parent
SCR = DIR / "scratch"
FRAMES = ("inertial", "compensated")
N = 15
OFFSETS = np.arange(-12800, 12801) * 7.0
ZERO = len(OFFSETS) // 2
SIDE = 1024


def response(r, h, rates, power):
    """Match the moving profile, then project out all time-constant channels."""
    dnu = h.foff * 1e6
    f0 = (h.fch1 + h.foff * r.first) * 1e6
    center = 2.0 * r.anchor_hz
    ix = ((center + OFFSETS[None, :]) * rates[:, 1, None] - f0) / dnu
    sweep = np.abs(rates[:, 2] - rates[:, 0]) * center / dnu
    # A single per-row gain and one smooth time-average baseline. No clipping.
    a = int(np.floor(ix.min())) - SIDE - 16
    b = int(np.ceil(ix.max())) + SIDE + 16
    assert a >= 0 and b <= power.shape[1]
    y = power[:, a:b].astype(float)
    ix -= a
    y /= y.mean(axis=1, keepdims=True)
    y /= uniform_filter1d(y.mean(axis=0), 2 * SIDE + 1)
    y -= 1.0
    mean = y.mean(axis=0)
    # H has unit area per row, with the original 0.8-channel Gaussian,
    # uniform sweep, and linear interpolation between the native channels.
    full = np.zeros_like(OFFSETS)
    fixed = np.zeros_like(OFFSETS)
    reverse = np.zeros_like(OFFSETS)
    model = np.zeros_like(y)
    for i, (u, w) in enumerate(zip(ix, sweep)):
        k = int(np.ceil(w / 2 + 5))
        x = np.arange(-k, k + 1, dtype=float)
        filt = ndtr((x + w / 2) / 0.8) - ndtr((x - w / 2) / 0.8)
        filt /= filt.sum()
        j = u.astype(np.int64)
        d = u - j
        for obs, dst in [(y[i], full), (mean, fixed), (y[N - 1 - i], reverse)]:
            sm = correlate1d(obs, filt)
            dst += sm[j] * (1.0 - d) + sm[j + 1] * d
        j0 = j[ZERO]
        model[i, j0 - k : j0 + k + 1] += (1 - d[ZERO]) * filt
        model[i, j0 - k + 1 : j0 + k + 2] += d[ZERO] * filt
    assert abs(full[ZERO] - (model * y).sum()) < 1.0e-10
    assert abs(fixed[ZERO] - (model * mean).sum()) < 1.0e-10
    # Exact template norms at zero. Keep them fixed over the offset controls.
    info = (model**2).sum()
    static = N * (model.mean(axis=0) ** 2).sum()
    moving = info - static
    reverse_cross = (model * model[::-1]).sum() - static
    assert np.isclose(((model - model.mean(axis=0)) ** 2).sum(), moving)
    e = full / info
    s = fixed / static
    m = (full - fixed) / moving
    rev = (reverse - fixed) / moving
    # e,m,s estimate signed area in units of one native channel. The null
    # of a true moving profile has E[m-s] = 0. Extreme noise selected on e
    # predicts the same relation for white, equal-variance Gaussian noise.
    return np.stack([e, m, s, m - s, rev]), {
        "full_info": info,
        "moving_info": moving,
        "retained": moving / info,
        "reverse_leakage": reverse_cross / moving,
        "step_hz": dnu,
        "path_channels": (rates[-1, 2] - rates[0, 0]) * center / dnu,
        "maximum_over_mean": power[:, a:b].max() / power[:, a:b].mean(),
        "full": e[ZERO],
        "moving": m[ZERO],
        "static": s[ZERO],
        "difference": (m - s)[ZERO],
        "reversed_moving": rev[ZERO],
    }


def summarize(arr, **meta):
    """Report empirical control scales and lower-tail ranks, without p-values."""
    records = []
    for name, x in zip(
        ("full", "moving", "static", "difference", "reversed_moving"), arr
    ):
        controls = np.delete(x, ZERO)
        sd = controls.std(ddof=1)
        records.append(
            dict(
                **meta,
                component=name,
                signed_area_channels=x[ZERO],
                offset_mean=controls.mean(),
                offset_sd=sd,
                standardized=(x[ZERO] - controls.mean()) / sd,
                lower_rank=int((x <= x[ZERO]).sum()),
                grid_size=len(x),
                corr_full=np.corrcoef(controls, np.delete(arr[0], ZERO))[0, 1],
            )
        )
    return records


def selection_check(data):
    """Regress the new moving component on the original, selected score."""
    use = 71428 + np.rint(OFFSETS / 1.4).astype(int)
    original = []
    for part in ("early", "late"):
        for band in [0, 1]:
            with np.load(SCR / f"{part}_b{band}.npz", allow_pickle=False) as z:
                assert z["total"].shape == (3, 3, 142857)
                original.append(z["total"][:, :2, :][:, :, use].astype(float))
    old = np.mean(original, axis=0)
    # Axes of data are band, date, direction, frame, component and offset.
    target, reference = data.mean(axis=(0, 1))
    records = []
    controls = OFFSETS != 0
    for j, frame in enumerate(FRAMES):
        for i, (direction, v) in enumerate(
            [
                ("target", target),
                ("reference", reference),
                ("contrast", target - reference),
            ]
        ):
            x = old[i, j]
            y = v[j, 1]
            rev = v[j, 4]
            slope, intercept = np.polyfit(x[controls], y[controls], 1)
            pred = slope * x + intercept
            residual = y - pred
            sel = controls & (x < np.quantile(x[controls], 0.01))
            records.append(
                {
                    "frame": frame,
                    "direction": direction,
                    "original_mean": x[ZERO],
                    "corr_original_moving": np.corrcoef(x[controls], y[controls])[0, 1],
                    "observed_moving": y[ZERO],
                    "predicted_moving": pred[ZERO],
                    "residual_in_control_sd": residual[ZERO]
                    / residual[controls].std(ddof=1),
                    "n_low_controls": int(sel.sum()),
                    "n_moving_negative": int((y[sel] < 0).sum()),
                    "n_below_minus_two_sd": int(
                        (
                            y[sel] < y[controls].mean() - 2 * y[controls].std(ddof=1)
                        ).sum()
                    ),
                    "n_reversed_nonnegative": int((rev[sel] >= 0).sum()),
                }
            )
    return records


def main():
    q = pd.read_csv(DIR / "forecast.csv")
    h = pd.read_csv(DIR / "headers.csv").set_index("key")
    with np.load(SCR / "paths.npz", allow_pickle=False) as f:
        paths = f["ratio"]
    assert paths.shape == (2, 2, 50, N, 3)
    records = []
    result = []
    saved = []
    spikes = []
    for band in [0, 1]:
        g = q.loc[q.band == band].reset_index(drop=True)
        assert list(g.key) == list(q.key.unique()) and len(g) == 50
        assert g.source.str.endswith("_S").tolist() == [True, False] * 25
        scans = []
        for i, r in enumerate(g.itertuples()):
            with np.load(SCR / f"{r.key}_{r.band}.npz", allow_pickle=False) as data:
                assert data["valid"].shape == (N,) and data["valid"].all()
                y = data["power"]
                assert y.shape == (N, r.stop - r.first) and np.isfinite(y).all()
            # Report isolated high-power channels which might bias baselines.
            row, col = np.unravel_index(y.argmax(), y.shape)
            ratio = y[row, col] / y[row].mean()
            if ratio > 10:
                freq = 1e6 * (
                    h.loc[r.key, "fch1"] + h.loc[r.key, "foff"] * (r.first + col)
                )
                sep = np.abs(freq - paths[:, band, i] * 2 * r.anchor_hz).min()
                spikes.append(
                    {
                        "key": r.key,
                        "band": band,
                        "hz": freq,
                        "native_channel": r.first + col,
                        "rows_same_peak": int((y.argmax(axis=1) == col).sum()),
                        "peak_over_row_mean": ratio,
                        "nearest_track_hz": sep,
                    }
                )
            values = []
            for j, frame in enumerate(FRAMES):
                rates = paths[j, band, i]
                assert (
                    abs(rates[0, 0] * 2 * r.anchor_hz - getattr(r, "start_" + frame))
                    < 1e-4
                )
                curves, stats = response(r, h.loc[r.key], rates, y)
                records.append(
                    dict(
                        key=r.key,
                        day=r.day,
                        source=r.source,
                        band=band,
                        frame=frame,
                        **stats,
                    )
                )
                values.append(curves)
            scans.append(np.stack(values))
        # Equal weight by date for each pointing label. Distinct test per motion.
        scans = np.stack(scans)
        dates = np.stack(
            [
                scans[g.day.to_numpy() == day]
                .reshape(-1, 2, *scans.shape[1:])
                .mean(axis=0)
                for day in sorted(g.day.unique())
            ]
        )
        saved.append(dates)
    data = np.stack(saved)
    for j, frame in enumerate(FRAMES):
        for band in [0, 1, "both"]:
            dates = data.mean(axis=0) if band == "both" else data[band]
            on, ref = dates.mean(axis=0)[:, j]
            for direction, a in [
                ("target", on),
                ("reference", ref),
                ("contrast", on - ref),
            ]:
                result.extend(summarize(a, band=band, frame=frame, direction=direction))
    for name, rows in [
        ("scans", records),
        ("components", result),
        ("selection", selection_check(data)),
        ("spikes", spikes),
    ]:
        df = pd.DataFrame(rows)
        df.to_csv(
            OUT / (name + ".csv"),
            index=False,
            float_format="%.10g",
            lineterminator="\n",
        )
    print(pd.DataFrame(result).query("band == 'both'").round(5).to_string(index=False))
    print(
        pd.DataFrame(records)
        .describe()
        .loc[["min", "max", "mean"]]
        .round(5)
        .to_string()
    )


if __name__ == "__main__":
    main()
