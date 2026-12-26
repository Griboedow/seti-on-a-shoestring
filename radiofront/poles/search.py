"""Transfer one relative timing offset between two pulses across dates and instruments."""

from pathlib import Path

import numpy as np
import pandas as pd
from numpy.lib.stride_tricks import sliding_window_view

HERE = Path(__file__).resolve().parent
LABELS = ["Feb_ASKAP", "Mar_ASKAP", "Apr_ATCA"]
SHIFTS = np.arange(-22, 22)
CELLS = (np.arange(44)[None, :] + SHIFTS[:, None]) % 44


def smooth(x):
    box = sliding_window_view(x, 9, axis=-1)
    n = np.isfinite(box).sum(axis=-1)
    return np.nansum(box, axis=-1) / np.where(n >= 5, n, np.nan)


def compare(x):
    # Axes of x: date, pulse, frequency half, padded time.
    r = x[..., 4:-4] - smooth(x)
    a = r[:, 0, :, None, :]
    b = r[:, 1, ::-1, :][..., CELLS]
    valid = np.isfinite(a) & np.isfinite(b)
    n = valid.sum(axis=-1)

    def unit(v):
        s = np.where(valid, v, 0)
        s -= valid * s.sum(axis=-1, keepdims=True) / n.clip(min=1)[..., None]
        norm = np.linalg.norm(s, axis=-1, keepdims=True)
        return s / np.where(norm > 0, norm, np.nan)

    c = -(unit(a) * unit(b)).sum(axis=-1)
    c[n < 20] = np.nan
    return c.min(axis=1), c, n


def rank(x, value):
    return (
        float((x[np.isfinite(x)] >= value - 1e-12).mean())
        if np.isfinite(value)
        else np.nan
    )


def measure(y, blank):
    scores, channels, counts = compare(y)
    train = np.where(abs(SHIFTS) <= 4, scores[0], np.nan)
    j = int(np.nanargmax(train))
    results = []
    for i, name in enumerate(LABELS):
        v = scores[i, j]
        p = rank(scores[i], v)
        valid = np.isfinite(scores[i]).sum()
        passed = valid >= 30 and v >= 0.30 and p <= 0.10 and blank[i, j] < v
        results.append(
            {
                "sample": name,
                "lag_s": 10 * SHIFTS[j],
                "paired": counts[i, :, j].min(),
                "low_high": channels[i, 0, j],
                "high_low": channels[i, 1, j],
                "score": v,
                "blank": blank[i, j],
                "shifts": valid,
                "p": p,
                "passed": int(passed),
            }
        )
    combined = scores[1, :, None] + scores[2, None, :]
    p = rank(combined, combined[j, j])
    ok = p <= 0.01 and all(row["passed"] for row in results[1:])
    return results, p, ok, scores


def run():
    with np.load(HERE / "profiles.npz") as f:
        x = f["profiles"]
    assert x.shape == (3, 2, 2, 2, 52)
    y = x[:, 0]
    blank = compare(x[:, 1])[0]
    rows, p, ok, scores = measure(y, blank)
    out = pd.DataFrame(rows)
    print(out.to_string(index=False), p, ok)
    out.to_csv(HERE / "transfer.csv", float_format="%.10g", index=False)
    grid = pd.DataFrame({"lag_s": 10 * SHIFTS})
    for i, name in enumerate(LABELS):
        grid[name] = scores[i]
        grid[name + "_blank"] = blank[i]
    grid.to_csv(HERE / "scores.csv", float_format="%.10g", index=False)
    rng = np.random.default_rng(5464)
    baseline = np.nanmedian(x[:, 1], axis=-1, keepdims=True)
    envelope = np.maximum(
        0,
        smooth(np.pad(y, ((0, 0), (0, 0), (0, 0), (4, 4)), constant_values=np.nan))
        - baseline,
    )
    print(
        "Finite sample positions without a full model",
        np.argwhere(np.isfinite(y) & ~np.isfinite(envelope)),
    )
    envelope = np.nan_to_num(envelope, nan=0.0)
    trials = []
    for n in range(64):
        bits = rng.integers(2, size=(3, 2, 1, 52))
        complement = bits.copy()
        complement[:, 1] = 1 - bits[:, 0]
        same = np.repeat(bits[:, :1], 2, axis=1)
        for label, scale, z in [
            ("complement", 0.3, complement),
            ("complement", 0.8, complement),
            ("complement", 1.0, complement),
            ("independent", 1.0, bits),
            ("same", 1.0, same),
        ]:
            results, prob, accepted, _ = measure(y - scale * z * envelope, blank)
            lag = results[0]["lag_s"]
            trials.append(
                {
                    "trial": n,
                    "pattern": label,
                    "depth": scale,
                    "lag_s": lag,
                    "joint_p": prob,
                    "passed": int(accepted),
                    "exact": int(lag == 0),
                    "both": int(accepted and lag == 0),
                }
            )
    t = pd.DataFrame(trials)
    t.to_csv(HERE / "injections.csv", index=False, float_format="%.10g")
    print(t.groupby(["pattern", "depth"])[["passed", "exact", "both"]].sum())


if __name__ == "__main__":
    run()
