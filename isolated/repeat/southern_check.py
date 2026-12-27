"""Offline cross-check of the fixed alias windows and held-out translations."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
P, T = 10.7519, 1519.1041
FULL, T0 = 21.49856010168893, 1488.519308740108
CLOCK = {
    "locked": (FULL, T0),
    "interleaved": (FULL, T0 + FULL / 2),
    "T16": (P, T),
    "T16 even": (2 * P, T),
    "T16 odd": (2 * P, T + P),
}


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=2.0e-8, atol=2.0e-8, equal_nan=True)


def scale(data):
    """Use direct windows on the original CSV instead of rolling operations."""
    x = data.sort_values("bjd").reset_index(drop=True)
    t = x.bjd.to_numpy()
    idx = np.arange(len(t))
    valid = (idx >= 12) & (idx + 12 < len(t))
    valid[12:-12] &= (t[12:-12] - t[:-24] < 0.31) & (t[24:] - t[12:-12] < 0.31)
    valid &= (idx + 25 >= 18) & (len(t) - idx + 24 >= 18)
    use = idx[valid]
    region = use[:, None] + np.arange(-24, 25)
    for key in ("large", "small", "background"):
        flux = x[key].to_numpy()
        box = np.where((region >= 0) & (region < len(t)), flux[region.clip(0, len(t) - 1)], np.nan)
        loss = np.nanmedian(box, axis=1) - flux[use]
        err = x["sky_sigma" if key == "background" else key + "_error"].to_numpy()
        noise = max(1.4826 * np.median(abs(loss - np.median(loss))), np.median(err))
        x.loc[use, key + "_loss"] = loss
        z = loss / np.maximum(err[use], noise)
        x.loc[use, key + "_z"] = z if key == "background" else z.clip(-20, 20)
    return x.iloc[use]


def summary(t, z, p, t0, width):
    cycles = np.rint((t - t0) / p)
    mask = abs(t - t0 - cycles * p) <= width / 2
    k, n = np.unique(cycles[mask], return_counts=True)
    keep = mask & np.isin(cycles, k[n >= 2])
    if not keep.any():
        return np.nan
    return np.min(z[keep].sum(axis=0)) / np.sqrt(keep.sum())


def run():
    windows = pd.read_csv(ROOT / "alias_windows.csv")
    scores = pd.read_csv(ROOT / "alias_scores.csv")
    for split in ("train", "test"):
        file = ROOT / (split + ".csv.gz")
        assert (
            hashlib.sha256(file.read_bytes()).hexdigest() in (ROOT / "southern_plan.md").read_text()
        )
        raw = pd.read_csv(file).query("tic==150322222")
        data = pd.concat([scale(q) for _, q in raw.groupby("sector")]).sort_values("bjd")
        t = data.bjd.to_numpy()
        z = data[["large_z", "small_z"]].to_numpy()
        assert 2 not in data.sector.values
        assert np.all((data.sector.values >= 11) == (split == "test"))
        rows = windows[windows.split == split]
        for r in rows.itertuples(index=False):
            period, start = CLOCK[r.clock]
            time = start + r.cycle * period
            same(time, r.btjd)
            half = r.hours / 48
            if r.widened:
                half += 2 * np.sqrt(0.0085**2 + (0.0057 * (time - T) / P) ** 2)
            same(r.half_hours, half * 24)
            a = abs(t - time) <= half
            assert a.sum() == r.n
            if r.n:
                s = z[a].sum(axis=0) / np.sqrt(r.n)
                same(s, [r.large, r.small])
                same(data.loc[a, "background_z"].sum() / np.sqrt(r.n), r.background)
                same(np.median(data.loc[a, "large_loss"]), r.large_rate)
                same(np.median(data.loc[a, "small_loss"]), r.small_rate)
                assert r.hit == (r.n >= 2 and min(s) >= 3.0)
            else:
                assert not r.hit
        for r in scores[scores.split == split].itertuples(index=False):
            w = rows[
                (rows.clock == r.clock) & (rows.hours == r.hours) & (rows.widened == r.widened)
            ]
            assert (w.n >= 2).sum() == r.available and w.hit.sum() == r.hits
            if not r.widened:
                period, start = CLOCK[r.clock]
                same(summary(t, z, period, start, r.hours / 24), r.score)
                if split == "test":
                    null = np.array(
                        [
                            summary(t, z, period, start + j * period / 1000, r.hours / 24)
                            for j in range(1000)
                        ]
                    )
                    assert np.isfinite(null).sum() == r.translations
                    same(np.count_nonzero(null >= r.score - 1.0e-8) / r.translations, r.upper_rank)
        if split == "train":
            s = raw[raw.sector == 8].bjd.to_numpy()
            assert np.min(abs(s - (T + P))) > 0.6
            assert np.min(abs(s - T)) < 0.011 and np.min(abs(s - (T + 2 * P))) < 0.011
    print("Alias windows and reserved phase translations verified independently.")


if __name__ == "__main__":
    run()
