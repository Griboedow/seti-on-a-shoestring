"""Inspect drift-rate agreement after the locked detection test, without changing its decisions."""

import numpy as np
import pandas as pd
from scipy.fft import rfft
from scipy.ndimage import gaussian_filter1d

from comb import clock_motion
from comparison import panels
from local import WIDTH, interpolate
from matched import convolve, frequency, whiten
from original import original_on
from predict import CAD, DT, REL_TIME, ROOT, SIGMA, STEP, F, V, hits
from retrieve import BLOCKS, LOCATIONS, raw

VEL = np.arange(-250, 251) * 0.01
SHIFT = np.arange(-35, 36)
HALF = 620


def line(z, k):
    lo = np.floor(k).astype(int)
    row = np.arange(16)[:, None]
    return z[row, lo] + (z[row, lo + 1] - z[row, lo]) * (k - lo)


def inspect(x, frequency_hz, rate, width, first_hz, clock_rates):
    pos = (frequency_hz - first_hz) / STEP
    k = round(pos)
    left = max(0, (k - HALF) // 4096) * 4096
    right = min(x.shape[-1], ((k + HALF) // 4096 + 1) * 4096)
    assert 0 < k - HALF and k + HALF < x.shape[-1]
    y = whiten(x[:, left:right])[:, k - HALF - left : k + HALF - left]
    sigma = np.hypot(width, rate * DT / np.sqrt(12)) / STEP
    response = convolve(rfft(y), np.zeros(16), sigma)
    u = HALF + pos - k

    def trace(velocities):
        p = u + REL_TIME[:, None] * np.asarray(velocities)[None, :] / STEP
        return line(response, p).sum(axis=0)

    # The forecast width and sweep stay unchanged even when trying other rates.
    stats = trace([rate, 0.0, *clock_rates])
    grid = u + REL_TIME[:, None] * VEL[None, :] / STEP
    fit = np.stack([line(response, grid + delta).sum(axis=0) for delta in SHIFT])
    off, speed = np.unravel_index(fit.argmax(), fit.shape)
    at_zero = fit[len(SHIFT) // 2]
    record = {
        "mid_hz": frequency_hz,
        "predicted_rate": rate,
        "fitted_at_center": VEL[at_zero.argmax()],
        "free_rate": VEL[speed],
        "free_offset_hz": SHIFT[off] * STEP,
        "forecast_contrast": stats[0],
        "static_contrast": stats[1],
        "clock_A": stats[2],
        "clock_B": stats[3],
        "clock_C": stats[4],
        "best_exact_center": max(at_zero),
        "best_nearby": fit[off, speed],
    }
    grid_hz = np.arange(-600, 601, 6, dtype=float)
    view = gaussian_filter1d(y, 10.0 / STEP, axis=1)
    view = line(view, np.broadcast_to(u + grid_hz / STEP, (16, len(grid_hz))))
    return record, view, grid_hz


def comparison_rates():
    # A post-hoc shape check. A stronger, nearby free fit cannot turn a failed
    # prediction into a detection. Use the same width as the OFF comparison.
    records = []
    atlas = hits()
    for scan, power in panels().items():
        center, rates = interpolate(scan, "chord")
        f = float(center.mean())
        predicted = float(rates.mean())
        clocks = clock_motion(scan, atlas[scan])
        v = [f * clocks[k] for k in ("A", "B", "C")]
        values, _, _ = inspect(power, f, predicted, WIDTH, frequency(248, 0), v)
        records.append(dict(scan=scan, source=CAD.source.iloc[scan], **values))
    pd.DataFrame(records).to_csv(
        ROOT / "off_rates.csv", index=False, float_format="%.8f"
    )


def main():
    comparison_rates()
    loc = pd.read_csv(LOCATIONS)
    df = loc.merge(
        pd.read_csv(ROOT / "validation.csv"),
        on=["block", "model", "rank"],
        validate="one_to_one",
    )
    df["weaker"] = df[["z1", "z2"]].min(axis=1)
    most_training = df.weaker.idxmax()
    most_validated = df.minimum.idxmax()
    train = df.groupby("block").weaker.idxmax().to_list()
    test = df.groupby("block").minimum.idxmax().to_list()
    selected = sorted(set(train + test))
    _, existing = original_on()
    clocks = pd.read_csv(ROOT / "anchors.csv")
    records = []
    waterfalls = []
    for b in [248] + BLOCKS:
        trials = []
        if b == 248:
            trials.append(("MLc1", F[0], 1.0, True, True, "target"))
        else:
            for i in selected:
                r = df.loc[i]
                if r.block != b:
                    continue
                tag = (
                    "training"
                    if i == most_training
                    else ("validation" if i == most_validated else "")
                )
                trials.append(
                    (
                        f"{b}_{r.model}_{r['rank']}",
                        r.mid1_hz,
                        r.factor,
                        i in train,
                        i in test,
                        tag,
                    )
                )
        for j in range(3):
            p = existing[2 * j] if b == 248 else raw(b, j + 1)[1]
            anchor = clocks[clocks.visit == j + 1]
            for label, f1, a, local_best, held_best, tag in trials:
                fr = f1 + a * (F[j] - F[0])
                velocities = fr * anchor.rate_hz_s.to_numpy() / anchor.mid_hz.to_numpy()
                row, image, hz = inspect(
                    p, fr, a * V[j], abs(a) * SIGMA[j], frequency(b, 0), velocities
                )
                records.append(
                    dict(
                        name=label,
                        block=b,
                        visit=j + 1,
                        training_top=local_best,
                        heldout_top=held_best,
                        display=tag,
                        **row,
                    )
                )
                if tag:
                    for m, signal in enumerate(image):
                        waterfalls.append(
                            dict(
                                display=tag,
                                name=label,
                                visit=j + 1,
                                integration=m,
                                **{f"hz_{int(freq)}": s for freq, s in zip(hz, signal)},
                            )
                        )
        print("Inspected rates", b, flush=True)
    table = pd.DataFrame(records)
    table.to_csv(ROOT / "kinematics.csv", index=False, float_format="%.7f")
    pd.DataFrame(waterfalls).to_csv(
        ROOT / "waterfalls.csv", index=False, float_format="%.4f"
    )
    print(
        table[table.display != ""][
            [
                "name",
                "visit",
                "predicted_rate",
                "fitted_at_center",
                "free_rate",
                "free_offset_hz",
                "forecast_contrast",
                "best_nearby",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
