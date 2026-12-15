"""Verify the frozen resolved-half replay. The default mode never needs the network."""
import argparse
import hashlib

import numpy as np
import pandas as pd

from scan import CHUNK, N, SECTORS, NULLS, profiles, schedule, test
from source import (HERE, OLD, DESIGN, CALIBRATED, FINISHED, diagnostics, entries,
                    pin, sectors)
from study import calibrate, experiments, observe, trial
import timing


def direct(block):
    # Different implementation of the same response, with explicit pair products.
    start = np.arange(CHUNK-5)
    exposures = block[start[:, None]+np.arange(6)]
    h = exposures@np.array([1., 1., 1., -1., -1., -1.])
    rms = np.sqrt(np.nanmean(h*h))
    h = np.clip(h/rms, -4., 4.)
    v = h[np.arange(N)[:, None]+6*np.arange(6)]*(-1.)**np.arange(6)
    i, j = np.triu_indices(6, 1)
    pairs = (v[:, i]*v[:, j]).mean(-1).reshape(59, 36)
    return np.nanmean(pairs, axis=0), np.isfinite(pairs).sum(0)


def independent(data):
    for s, (x, meta) in data.items():
        raw, count, _ = profiles(x)
        use = np.nonzero(count.min(1) >= 8)[0]
        assert len(use) >= 10
        for k in (0, 1):
            for c in [use[0], use[len(use)//2], use[-1]]:
                q, n = direct(x[k, c])
                np.testing.assert_array_equal(n, count[c])
                np.testing.assert_allclose(q, raw[k, c], atol=1e-10)
        # Reproduce all 999 rotations by indexing chunks instead of multiplying a matrix.
        result = test(raw, count, s)
        rng = np.random.default_rng([59127, s])
        shifts = rng.integers(6, size=(999, len(use)))
        for k in (0, 1):
            q = raw[k, use]
            mean = np.stack([q[:, j::6].mean(1) for j in range(6)], axis=1)
            q = q-np.tile(mean, (1, 6))
            z = q.mean(0)
            null = sum(q[i, (np.arange(36)+6*offset[:, None]) % 36]
                       for i, offset in enumerate(shifts.T))/len(use)
            ranks = (1+(null >= z-1e-12).sum(0))/1000
            np.testing.assert_allclose(z, result["z"][k], atol=1e-12)
            np.testing.assert_array_equal(ranks, result["fixed"][k])
            assert (1+(null.max(1) >= z.max()-1e-12).sum())/1000 == result["maximum"][k]
    # One missing sample excludes every interval that touches it.
    unit = np.ones((1, 1, CHUNK))
    unit[0, 0, 100] = np.nan
    _, count, z = profiles(unit)
    np.testing.assert_array_equal(np.flatnonzero(~np.isfinite(z[0, 0])), np.arange(65, 101))
    assert (count == 58).all()


def paired(data):
    # Same 24 messages, frame clock and complete-chunk masks as word_clock.
    for s in SECTORS:
        x = data[s][0]
        ticks = x.reshape(2, -1, 3).mean(-1)
        n = ticks.shape[1]//2
        q = np.arange(n)
        for i in range(24):
            phase, blocked, _ = schedule("paired", i, s, x.shape[1])
            assert phase == 6*(i % 6)
            a = (x*(1.-blocked)).reshape(2, -1, 6).sum(-1)/3
            w = (q-i%6)//6+1
            g = np.random.default_rng([9181, 600+i, s-53])
            bit = g.integers(2, size=w.max()+1)[w]
            wt = 1.-(bit+(q-i%6)%2)%2
            summed = wt*ticks[:, ::2]+(1.-wt)*ticks[:, 1::2]
            np.testing.assert_allclose(a, summed, atol=1e-11, equal_nan=True)
    old = pd.read_csv(OLD/"validation.csv")
    mask = (old.pattern == "alt") & (old.contrast == 1) & (old.method == "angular")
    assert mask.sum() == 24 and old[mask].exact.sum() == 1


def replays(data):
    scores = pd.read_csv(HERE/"injections.csv")
    summary = pd.read_csv(HERE/"sensitivity.csv")
    assert len(scores) == sum(n for _, _, n in experiments())
    for index, (mode, depth, times) in enumerate(experiments()):
        chosen = scores[(scores["mode"] == mode) & (scores.depth == depth)].reset_index(drop=True)
        assert list(chosen.trial) == list(range(times))
        row = summary.iloc[index]
        assert row["mode"] == mode and row.depth == depth and row.trials == times
        for field in ("exact", "blind", "acquired", "transfer", "accurate"):
            assert chosen[field].sum() == row[field]
        if mode not in NULLS:
            np.testing.assert_allclose(row.median_worst, chosen.worst.median(), atol=1e-12)
            assert np.array_equal(chosen.accurate, chosen.worst >= .8)
            assert np.array_equal(chosen.exact, chosen.blind & (chosen.anchor == chosen.target))
        i = (3+7*index) % times
        expected = pd.DataFrame([trial(data, mode, depth, i)])
        observed = chosen.iloc[[i]].reset_index(drop=True)
        pd.testing.assert_frame_equal(observed, expected, check_dtype=False, check_exact=False,
                                      atol=1e-10, rtol=2e-8)


def fetch():
    import requests
    for r, _ in entries():
        name = r.url.split("/")[-1]
        local = HERE/"scratch"/name
        if not (OLD/"scratch"/name).exists() and not local.exists():
            r0 = requests.get(r.url, timeout=(15, 80))
            r0.raise_for_status()
            assert hashlib.sha256(r0.content).hexdigest() == r.sha256
            local.parent.mkdir(exist_ok=True)
            local.write_bytes(r0.content)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="also check all five cached FITS files")
    parser.add_argument("--fetch", action="store_true", help="retrieve missing FITS and check them")
    parser.add_argument("--all", action="store_true", help="also recompute every injected replay")
    args = parser.parse_args()
    for f, names in [("plan", DESIGN), ("calibration_lock", CALIBRATED), ("results_lock", FINISHED)]:
        pin(f+".json", names)
    data = sectors()
    independent(data)
    paired(data)
    replays(data)
    if args.fetch:
        fetch()
    if args.raw or args.fetch:
        diagnostics()
        timing.times()
    if args.all:
        calibrate()
    timing.stress()
    observe()
    print("Verified the five sector scans, exposure masks, paired schedules and injection summary.")

