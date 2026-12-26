"""Cross-line prediction of a phase modulation spacing on real spectral backgrounds."""

from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.special import jv

from extract import FREQUENCY, HERE

RATIO = FREQUENCY[1] / FREQUENCY[0]
TRIALS = 4095
SPACING = np.arange(16, 27)
VELOCITY = np.rint(SPACING * RATIO).astype(int)
ALL = np.arange(16, VELOCITY.max() + 1)
CORE = np.arange(-2, 3)
NEAR = np.array([-6, -5, -4, 4, 5, 6])


def measure(x):
    """Measure rows independently without reference to the modulation search."""
    n = np.isfinite(x).sum(axis=-1)
    j = np.arange(x.shape[-1])
    outer = (j < n[:, None] // 4) | (j >= (n - n // 4)[:, None])
    bg = np.where(n[:, None] == 0, 0, np.where(outer, x, np.nan))
    baseline = np.nanmedian(bg, axis=-1)
    noise = np.maximum(
        1.42, 1.4826 * np.nanmedian(np.abs(bg - baseline[:, None]), axis=-1)
    )
    y = np.nan_to_num(x - baseline[:, None])
    peak = np.argmax(np.where(abs(j - (n[:, None] - 1) / 2) <= 7, y, -np.inf), axis=-1)
    present = (peak >= 35) & (peak + 35 < n)
    peak = np.clip(peak, 35, x.shape[1] - 36)
    row = np.arange(len(y))
    height = y[row, peak]
    width = np.ones(len(y), dtype=int)
    for sign in (-1, 1):
        half = (
            y[row[:, None], peak[:, None] + sign * np.arange(1, 6)]
            >= height[:, None] / 2
        )
        width += np.cumprod(half, axis=1).sum(axis=1)
    keep = present & (height >= 6 * noise) & (width <= 5)
    core = np.maximum(0, y[row[:, None], peak[:, None] + CORE])
    return {
        "ok": keep,
        "n": n,
        "peak": peak,
        "height": height,
        "noise": noise,
        "width": width,
        "y": y,
        "core": core,
    }


def score(measures):
    good = measures["ok"]
    y = measures["y"][good]
    core = measures["core"][good]
    h = core / np.linalg.norm(core, axis=1)[:, None]
    row = np.arange(len(y))[:, None, None, None]
    shifts = ALL[:, None] * [-1, 1]
    center = measures["peak"][good, None, None] + shifts
    samples = y[row, center[..., None] + CORE]
    bg = np.median(y[row, center[..., None] + NEAR], axis=-1)
    denom = measures["noise"][good] * np.sqrt(1 + h.sum(axis=1) ** 2 / 6)
    return (
        np.sum(h[:, None, None, :] * (samples - bg[..., None]), axis=-1)
        / denom[:, None, None]
    )


def narrow(raw):
    a = measure(raw.reshape(-1, raw.shape[-1]))
    keep = a["ok"].reshape(len(raw), 2).all(axis=1)
    a["ok"] = np.repeat(keep, 2)
    s = score(a).reshape((-1, 2, len(ALL), 2))
    return keep, s, a


@lru_cache(maxsize=24)
def transfers(n):
    rng = np.random.default_rng(12873)
    groups = []
    for b in range(max(n // 16, 1)):
        lo = b * 16
        hi = lo + 16 if n - lo >= 32 else n
        idx = np.arange(lo, hi, dtype=np.int16)
        groups.append(rng.permuted(np.broadcast_to(idx, (TRIALS, hi - lo)), axis=1))
    return np.vstack([np.arange(n, dtype=np.int16), np.hstack(groups)])


def local(a, b, c):
    balanced = (np.min(a, axis=-1) >= 0.5 * np.max(a, axis=-1)) & (
        np.min(b, axis=-1) >= 0.5 * np.max(b, axis=-1)
    )
    minimum = np.minimum(a.min(axis=-1), b.min(axis=-1))
    return np.where(
        (minimum >= 4.5) & balanced & (b.min(axis=-1) - c.min(axis=-1) >= 1),
        minimum,
        0.0,
    )


def test(pages, s, detail=False):
    """Keep 84 GHz pairs fixed. Permute only which offset is tested in the other line."""
    n = len(pages)
    if n == 0:
        return {"n": 0, "pass": False, "flags": 0}
    i = np.arange(n)
    best = np.argmax(np.min(s[:, 0, : len(SPACING)], axis=-1), axis=1)
    low = s[i, 0, best]
    high = s[:, 1, : len(SPACING)]
    control = s[:, 1, VELOCITY - 16]
    h, c = high.min(axis=-1), control.min(axis=-1)
    diff = np.clip(h, -4, 4) - np.clip(c, -4, 4)
    d = diff[i, best]
    shuffled = best[transfers(n)]
    totals = diff[i, shuffled].sum(axis=1)
    p = np.mean(totals >= totals[0])
    earlier = pages <= 204
    mean = h[i, best].mean()
    ok = (
        n >= 16
        and p <= 0.01
        and d[earlier].sum() > 0
        and d[~earlier].sum() > 0
        and mean > 0
    )
    peaks = local(low[:, None, :], high, control)
    hits = peaks[i, best]
    out = {
        "n": n,
        "d": totals[0],
        "early": d[earlier].sum(),
        "late": d[~earlier].sum(),
        "mean_upper": mean,
        "p": p,
        "pass": ok,
        "flags": np.count_nonzero(hits),
    }
    if not detail:
        return out
    flags = peaks[i, shuffled]
    null_counts = (flags > 0).sum(axis=1)
    null_max = flags.max(axis=1)
    out.update(
        null_d_mean=totals[1:].mean(),
        null_d_sd=totals[1:].std(),
        null_flag_mean=null_counts[1:].mean(),
        p_flags=np.mean(null_counts >= null_counts[0]),
        max_flag=null_max[0],
        p_max_flag=np.mean(null_max >= null_max[0]),
    )
    cols = {
        "page": pages,
        "q": SPACING[best],
        "qv": VELOCITY[best],
        "difference": d,
        "flag": hits,
    }
    for name, pairs in [
        ("low", low),
        ("high", high[i, best]),
        ("gas", control[i, best]),
    ]:
        for side, value in zip(("left", "right"), pairs.T):
            cols[name + "_" + side] = value
    return out, pd.DataFrame(cols), totals


def inject(x, measures, q, beta, velocity=False):
    """Split the positive central five bins without changing the rest of the spectrum."""
    grid = x.copy().reshape(-1, x.shape[-1])
    ids = np.flatnonzero(measures["ok"])
    if len(ids) != len(grid):
        raise ValueError("inject only into originally eligible pairs")
    j = np.arange(len(grid))
    core = measures["core"][ids]
    center = measures["peak"][ids, None] + CORE
    n = measures["n"][ids]
    grid[j[:, None], center] -= core
    step = q[:, None] * np.array([1, RATIO if velocity else 1])
    beta = np.broadcast_to(beta, len(x)).repeat(2)
    for order in range(-6, 7):
        offset = order * step.ravel()
        shift = np.floor(offset).astype(int)
        frac = offset - shift
        power = jv(order, beta) ** 2
        for extra, weight in enumerate([1 - frac, frac]):
            idx = center + shift[:, None] + extra
            visible = (idx >= 0) & (idx < n[:, None])
            yy = np.broadcast_to(j[:, None], idx.shape)[visible]
            grid[yy, idx[visible]] += (core * (power * weight)[:, None])[visible]
    return grid.reshape(x.shape)


def sensitivity(pages, raw, measures):
    rng = np.random.default_rng(12874)
    rows = []
    for trial in range(64):
        q = rng.uniform(16, 26, len(pages))
        sparse = rng.random(len(pages)) < 0.2
        for name, beta, gas in [
            ("0.4", 0.4, False),
            ("0.75", 0.75, False),
            ("1.0", 1.0, False),
            ("1.3", 1.3, False),
            ("20pct", sparse.astype(float), False),
            ("gas", 1.0, True),
        ]:
            x = inject(raw, measures, q, beta, velocity=gas)
            keep, s, _ = narrow(x)
            rows.append(dict(case=name, trial=trial, **test(pages[keep], s)))
    table = pd.DataFrame(rows)
    table.to_csv(HERE / "recovery.csv", index=False, float_format="%.9g")
    print(
        table.groupby("case", sort=False).agg(
            n_min=("n", "min"),
            n_med=("n", "median"),
            n_max=("n", "max"),
            passes=("pass", "sum"),
            med_d=("d", "median"),
            med_p=("p", "median"),
            flags=("flags", "sum"),
            any_flags=("flags", lambda x: np.count_nonzero(x)),
        )
    )


def main():
    raw = np.load(HERE / "profiles.npz")["traces"].astype(float)[6:]
    pages = np.arange(7, 7 + len(raw))
    keep, s, a = narrow(raw[:, :2])
    print(
        "single",
        a["ok"].shape,
        measure(raw[:, 0])["ok"].sum(),
        measure(raw[:, 1])["ok"].sum(),
    )
    pages = pages[keep]
    out, table, _null = test(pages, s, True)
    contrast = [dict(sample="all", **out)]
    alternate = np.ones(len(pages), dtype=bool)
    for j in range(1, len(pages)):
        alternate[j] = not (alternate[j - 1] and pages[j] == pages[j - 1] + 1)
    thin, _, _ = test(pages[alternate], s[alternate], True)
    contrast.append(dict(sample="thinned", **thin))
    print(pd.DataFrame(contrast).T)
    pd.DataFrame(contrast).to_csv(
        HERE / "summary.csv", index=False, float_format="%.9g"
    )
    for tag, band in [("low", 0), ("high", 1)]:
        for key in ("peak", "height", "noise", "width"):
            table[tag + "_" + key] = a[key].reshape(-1, 2)[keep, band]
    table.to_csv(HERE / "scores.csv", index=False, float_format="%.9g")
    print("q histogram", table.q.value_counts().sort_index().to_dict())
    print(
        "earlier",
        (pages <= 204).sum(),
        "high positive",
        (table[["high_left", "high_right"]].min(axis=1) > 0).sum(),
    )
    control = []
    for band in range(2, len(FREQUENCY)):
        b = measure(raw[keep, band])
        h = score(b)
        q = table.q.to_numpy()[b["ok"]]
        for p, spacing, (left, right) in zip(
            pages[b["ok"]], q, h[np.arange(len(q)), q - 16]
        ):
            control.append(
                {
                    "page": p,
                    "band": band,
                    "GHz": FREQUENCY[band],
                    "q": spacing,
                    "left": left,
                    "right": right,
                    "minimum": min(left, right),
                }
            )
    controls = pd.DataFrame(control)
    controls.to_csv(HERE / "controls.csv", index=False, float_format="%.9g")
    print(controls.groupby("band").minimum.agg(["count", "mean", "max"]))
    sensitivity(pages, raw[keep, :2], a)


if __name__ == "__main__":
    main()
