"""Reconcile the published T16 ephemeris with the original locked clock."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from series import standardize

ROOT = Path(__file__).resolve().parent
TIC = 150322222
T16_PERIOD = 10.7519
T16_EPOCH = 1519.1041
T16_WIDTH = 0.02368 * T16_PERIOD
PERIOD = 21.49856010168893
EPOCH = 1488.519308740108
CLOCKS = {
    "locked": (PERIOD, EPOCH),
    "interleaved": (PERIOD, EPOCH + PERIOD / 2),
    "T16": (T16_PERIOD, T16_EPOCH),
    "T16 even": (2 * T16_PERIOD, T16_EPOCH),
    "T16 odd": (2 * T16_PERIOD, T16_EPOCH + T16_PERIOD),
}


def load(name):
    file = ROOT / (name + ".csv.gz")
    assert hashlib.sha256(file.read_bytes()).hexdigest() in (ROOT / "southern_plan.md").read_text()
    raw = pd.read_csv(file)
    data = standardize(raw[raw.tic == TIC])
    assert (data.sector != 2).all() and (data.sector.isin([11, 12, 13]) == (name == "test")).all()
    return data


def measurements(g):
    t = g.bjd.to_numpy()
    z = g[["large_z", "small_z"]].to_numpy().clip(-20, 20)
    assert np.all(np.diff(t) > 0)
    return t, z


def timing(t, period, epoch, width, wide):
    first = int(np.ceil((t.min() - epoch - 0.5) / period))
    last = int(np.floor((t.max() - epoch + 0.5) / period))
    cycle = np.arange(first, last + 1)
    times = epoch + cycle * period
    half = np.full(times.shape, width / 2)
    if wide:
        # Use the larger reported uncertainty on the T16 period on both sides.
        half += 2 * np.hypot(0.0085, 0.0057 * np.abs((times - T16_EPOCH) / T16_PERIOD))
    left = np.searchsorted(t, times - half)
    right = np.searchsorted(t, times + half, side="right")
    return cycle, times, half, left, right


def translations(t, z, period, epoch, width, wide):
    """Same-phase windows for both apertures at 1,000 uniformly spaced offsets."""
    cycles = np.arange(
        np.floor((t.min() - epoch) / period) - 1, np.ceil((t.max() - epoch) / period) + 2
    )
    center = epoch + period * cycles
    half = np.full(center.shape, width / 2)
    if wide:
        half += 2 * np.hypot(0.0085, 0.0057 * np.abs((center - T16_EPOCH) / T16_PERIOD))
    times = center + period * np.arange(1000)[:, None] / 1000
    left = np.searchsorted(t, times - half)
    right = np.searchsorted(t, times + half, side="right")
    n = right - left
    support = n >= 2
    count = (n * support).sum(axis=1)
    prefix = np.vstack((np.zeros((1, 2)), np.cumsum(z, axis=0)))
    total = np.sum((prefix[right] - prefix[left]) * support[:, :, None], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        values = total.min(axis=1) / np.sqrt(count)
    # Retain all supported translations, even for subsets with only one event.
    rank = (
        np.count_nonzero(values >= values[0] - 1e-8) / np.isfinite(values).sum()
        if count[0]
        else np.nan
    )
    return values[0], int(np.isfinite(values).sum()), rank


def run_windows(g, split, key, width, wide):
    t, z = measurements(g)
    period, epoch = CLOCKS[key]
    cycle, centers, half, lo, hi = timing(t, period, epoch, width, wide)
    base = {"split": split, "clock": key, "hours": 24 * width, "widened": wide}
    records = []
    windows = []
    for j, time, h, left, right in zip(cycle, centers, half, lo, hi):
        part = g.iloc[left:right]
        n = len(part)
        one = dict(**base, cycle=j, btjd=time, half_hours=24 * h, n=n, hit=False)
        if n:
            assert part.sector.nunique() == 1
            a, b = z[left:right].sum(axis=0) / np.sqrt(n)
            one.update(
                sector=int(part.sector.iloc[0]),
                large=a,
                small=b,
                background=part.background_z.sum() / np.sqrt(n),
                large_rate=part.large_loss.median(),
                small_rate=part.small_loss.median(),
                hit=bool(n >= 2 and min(a, b) >= 3),
            )
            if n >= 2:
                windows.append(z[left:right])
        records.append(one)
    score, count, upper = translations(t, z, period, epoch, width, wide)
    if windows:
        all_samples = np.concatenate(windows)
        direct = all_samples.sum(axis=0).min() / np.sqrt(len(all_samples))
        assert np.isclose(score, direct, atol=1.0e-9)
    stats = dict(
        **base,
        available=len(windows),
        hits=sum(q["hit"] for q in records),
        score=score,
        translations=count,
        upper_rank=upper,
    )
    return stats, records


def episodes(g, split):
    t, z = measurements(g)
    high = np.flatnonzero(z.min(axis=1) >= 3.0)
    groups = np.flatnonzero(np.diff(t[high]) > 1 / 24) + 1
    for use in np.split(high, groups):
        if not len(use):
            continue
        center = np.average(t[use], weights=z[use].min(axis=1))
        row = {
            "split": split,
            "sector": int(g.sector.iloc[use[0]]),
            "btjd": center,
            "n": len(use),
            "span_hours": np.ptp(t[use]) * 24,
            "large_rate": g.large_loss.iloc[use].median(),
            "small_rate": g.small_loss.iloc[use].median(),
            "peak": z[use].min(axis=1).max(),
        }
        for key, (period, epoch) in CLOCKS.items():
            row[key.replace(" ", "_") + "_dt_hours"] = 24 * (
                (center - epoch + period / 2) % period - period / 2
            )
        yield row


def main():
    original = pd.read_csv(ROOT / "locked.csv")
    r = original[(original.tic == TIC) & (original.sign == 1)].iloc[0]
    assert abs(r.epoch - EPOCH) < 1.0e-9 and abs(r.period - PERIOD) < 1.0e-9
    stats, records, events = [], [], []
    for name in ("train", "test"):
        g = load(name)
        events.extend(episodes(g, name))
        for split, data in [(name, g)] + (
            [("sector8", g[g.sector == 8])] if name == "train" else []
        ):
            for key in CLOCKS:
                for width, wide in [(0.125, False), (T16_WIDTH, False)] + (
                    [(T16_WIDTH, True)] if key.startswith("T16") else []
                ):
                    summary, one = run_windows(data, split, key, width, wide)
                    stats.append(summary)
                    # Sector 8 is already among the training windows.
                    if split != "sector8":
                        records.extend(one)
    for name, rows in [
        ("alias_windows", records),
        ("alias_scores", stats),
        ("alias_events", events),
    ]:
        pd.DataFrame(rows).to_csv(ROOT / (name + ".csv"), index=False, float_format="%.13g")
    print(
        pd.DataFrame(stats).query("widened == False and hours > 6").round(3).to_string(index=False)
    )
    paired = pd.DataFrame(events).query("n>=2")
    print(
        paired[["split", "sector", "btjd", "n", "locked_dt_hours", "T16_dt_hours"]]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
