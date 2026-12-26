"""Invert the light-time map at both cadence edges on a finer phase grid."""

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
DT = 0.02043359821692
TOL = DT / 800
WAVES = {"steady": (365.25, 0), "one_year": (365.25, 499), "two_years": (730.5, 792)}


@lru_cache(maxsize=4)
def exposures(k, stage):
    a = np.load(HERE / "scratch" / f"{k}_{stage}.npy")
    assert np.all(np.diff(a[:, 0]) > 0)
    return a, cKDTree(a[:, [0]])


def hits(row, index, period, offset, phase, speed, amplitude):
    # Independent nearest-neighbor and charge selection for the artificial pulses.
    a, tree = exposures(row.kepid, ["early", "late"][index])
    limits = (a[[0, -1], 0] - (100 + offset)) / period
    n = np.arange(np.floor(limits[0]) - 1, np.ceil(limits[1]) + 2)
    emitted = offset + n * period
    arrival = 100 + emitted + amplitude * np.sin(speed * emitted + phase)
    rng = np.random.default_rng([83, row.kepid, row.seed, index])
    on = rng.random(n.size) < 0.3
    dist, nearest = tree.query(arrival[:, None])
    live = on & (dist <= DT / 2)
    frames = a[nearest[live]]
    value = frames[:, 4] + 0.02 * frames[:, 6]
    # Cosine >= 0.8 is equivalent to perpendicular power <= 9/16 of parallel power.
    good = (abs(frames[:, 3]) <= 3) & (value >= 8) & (frames[:, 5] <= 0.5625 * value**2)
    return np.column_stack((frames[good, 0] - 100, n[live][good], frames[good, 2]))


def inverse(edge, angles, speed, amplitude):
    x = edge
    for _ in range(4):
        x = edge - amplitude * np.sin(speed * x + angles[:, None])
    assert (
        np.max(abs(x + amplitude * np.sin(speed * x + angles[:, None]) - edge)) < 1e-11
    )
    return x


def intervals(t, n, speed, amplitude):
    assert np.all(n > 0) and np.all(np.diff(n) > 0)
    angles = 2 * np.pi * np.arange(512) / 512 if amplitude else np.zeros(1)
    left = inverse(t - DT / 2, angles, speed, amplitude)
    right = inverse(t + DT / 2, angles, speed, amplitude)
    lower = np.full(len(angles), 0.75)
    upper = np.full(len(angles), 12.0)
    # First reject impossible phases with a subset of the constraints.
    for indices in [
        np.linspace(0, len(n) - 1, min(len(n), 10), dtype=int),
        np.arange(len(n)),
    ]:
        good = np.flatnonzero(lower <= upper)
        if not len(good):
            break
        i, j = np.triu_indices(len(indices), 1)
        i, j = indices[i], indices[j]
        dn = n[j] - n[i]
        l, r = left[good], right[good]
        for start in range(0, len(i), 2048):
            b = slice(start, start + 2048)
            lo = ((l[:, j[b]] - r[:, i[b]]) / dn[b]).max(axis=1)
            hi = ((r[:, j[b]] - l[:, i[b]]) / dn[b]).min(axis=1)
            lower[good] = np.maximum(lower[good], lo)
            upper[good] = np.minimum(upper[good], hi)
        if len(indices) == len(n):
            break
    return angles, left, right, lower, upper


def pair(low, high):
    valid = low <= high
    if not valid.any():
        return False, True
    return low[valid].min() * (1 + TOL) < high[valid].max() * (1 - TOL), False


def check(t, n, speed, amplitude, period, epoch, phase):
    x = epoch + n * period
    miss = abs(t - x - amplitude * np.sin(speed * x + phase)).max() - DT / 2
    assert miss < 1e-9, miss


def evaluate(row, events, speed, amplitude):
    t, n, _ = events.T
    result = {
        "case": row.case,
        "window": row.window,
        "kepid": row.kepid,
        "seed": row.seed,
        "original": bool(row.ambiguous),
        "empty_original": (row.phases == 0),
    }
    if row.phases > 0:
        assert row.ambiguous == (row.low * (1 + TOL) < row.high * (1 - TOL))
        for name in ["low", "high"]:
            check(
                t,
                n,
                speed,
                amplitude,
                getattr(row, name),
                getattr(row, name + "_epoch"),
                getattr(row, name + "_phase"),
            )
    angles, left, right, lo, hi = intervals(t, n, speed, amplitude)
    result["exact128"], result["empty128"] = pair(lo[::4], hi[::4])
    result["exact512"], result["empty512"] = pair(lo, hi)
    # Optional convention assigning cycle zero to the first emission after BKJD 100.
    fixed_lo = np.maximum(lo, (left / (n + 1)).max(axis=1))
    fixed_hi = np.minimum(hi, (right / n).min(axis=1))
    result["bounded512"], _ = pair(fixed_lo, fixed_hi)
    assert result["original"] <= result["exact128"] <= result["exact512"]
    for lower, upper, bounded in [(lo, hi, False), (fixed_lo, fixed_hi, True)]:
        valid = lower <= upper
        if not valid.any():
            continue
        for name, p, k in [
            ("low", lower, np.where(valid, lower, np.inf).argmin()),
            ("high", upper, np.where(valid, upper, -np.inf).argmax()),
        ]:
            begin = (left[k] - n * p[k]).max()
            end = (right[k] - n * p[k]).min()
            if bounded:
                begin, end = max(0.0, begin), min(p[k], end)
            assert begin <= end + 1.0e-9
            epoch = (begin + end) / 2
            check(t, n, speed, amplitude, p[k], epoch, angles[k])
            if not bounded:
                result[name] = p[k]
                result[name + "_epoch"] = epoch
                result[name + "_phase"] = angles[k]
    return result


def main():
    original = pd.read_csv(HERE / "ambiguity_trials.csv.gz")
    assert len(original) == 9600
    assert not original.duplicated(["kepid", "seed", "case", "window"]).any()
    results = []
    for row in original.itertuples():
        orbit, seconds = WAVES[row.case]
        speed = 2 * np.pi / orbit
        amplitude = seconds / 86400
        rng = np.random.default_rng([260926, row.kepid, row.seed])
        period = np.exp(rng.uniform(np.log(0.75), np.log(12.0)))
        offset, phase = rng.uniform(0.0, period), rng.uniform(0.0, 2 * np.pi)
        assert np.allclose(
            [period, offset, phase],
            [row.period, row.offset, row.phase],
            atol=1e-13,
            rtol=0.0,
        )
        first = hits(row, 0, period, offset, phase, speed, amplitude)
        use = len(first) >= 6 and len(np.unique(first[:, 2])) >= 2
        assert use == row.eligible
        data = first
        if row.window == "both":
            data = np.vstack(
                (data, hits(row, 1, period, offset, phase, speed, amplitude))
            )
        assert len(data) == row.hits
        if not use:
            continue
        check(data[:, 0], data[:, 1], speed, amplitude, period, offset, phase)
        results.append(evaluate(row, data, speed, amplitude))
    df = pd.DataFrame(results)
    fields = [
        "original",
        "exact128",
        "exact512",
        "bounded512",
        "empty_original",
        "empty128",
        "empty512",
    ]
    g = df.groupby(["case", "window"])
    counts = g[fields].sum()
    counts.insert(0, "eligible", g.size())
    counts.to_csv(HERE / "exact.csv")
    changed = (df.original != df.exact512) | (df.empty_original != df.empty512)
    df[changed].to_csv(HERE / "exact_changes.csv", index=False, float_format="%.16g")
    print(counts.to_string())


if __name__ == "__main__":
    main()
