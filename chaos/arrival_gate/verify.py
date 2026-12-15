"""Independent fractional overlap, phase, significance and replay checks."""
import argparse

import numpy as np
import pandas as pd

from model import P, SECTORS, evaluate, preference
from source import (HERE, ORIGINAL, DESIGN, CALIBRATED, FINAL, controls, pin, prepare,
                    table)
from study import calibrate, inject, observe, replay, settings, summary


def direct(block, clock):
    # Explicit time-domain pair products with no quadratic interpolation trick.
    h = (np.lib.stride_tricks.sliding_window_view(block, 6)
         @ np.array([1., 1., 1., -1., -1., -1.]))
    h = np.clip(h/np.sqrt(np.nanmean(h*h)), -4., 4.)
    t = 2000*np.arange(len(block))+clock
    out = [[] for _ in range(P)]
    j, k = np.triu_indices(6, 1)
    for begin in range(len(block)-36):
        if not np.isfinite(block[begin:begin+37]).all():
            continue
        a, b = t[begin:begin+2]
        native = begin+np.arange(6)*6
        for g in range(int(np.ceil(a/500)), int(np.ceil(b/500))):
            frac = (500*g-a)/(b-a)
            v = ((1.-frac)*h[native]+frac*h[native+1])*(-1.)**np.arange(6)
            out[g % P].append((v[j]*v[k]).mean())
    return np.array([np.mean(row) for row in out]), np.array(list(map(len, out)))


def phase_check(data):
    anchor = None
    stages, contrasts = [], []
    for s, (x, t, _, _, geo) in data.items():
        raw = geo.responses(x)
        n = geo.keep.sum()
        assert n >= 10 and geo.glide <= .03
        for axis in (0, 1):
            for i in [0, n//2, n-1]:
                k = np.flatnonzero(geo.keep)[i]
                score, count = direct(x[0, k], t[k] if axis == 0 else np.zeros_like(t[k]))
                np.testing.assert_array_equal(count, geo.maps[axis][-1][k])
                np.testing.assert_allclose(score, raw[axis, 0, i], atol=1e-10)
        result = evaluate(raw, s, anchor)
        anchor = result["anchor"]
        stages.append(result)
        if s != 53:
            vals = []
            for k, p in enumerate(anchor):
                values = raw[k, :, :, p]
                baseline = raw[k, :, :, p % 24::24].mean(-1)
                vals.append(values-baseline)
            contrasts.append(vals[0]-vals[1])
        rolls = np.random.default_rng([82331, s]).integers(6, size=(999, n))
        for axis in [0, 1]:
            block = raw[axis, 0]
            m = np.stack([block[:, i::24].mean(1) for i in range(24)], axis=1)
            z = block-np.tile(m, (1, 6))
            idx = np.arange(P) if s == 53 else np.array([anchor[axis]])
            null = sum(row[(idx+24*offset[:, None]) % P] for row, offset in zip(z, rolls.T))/n
            p = (1+np.sum(null.max(1) >= z[:, anchor[axis]].mean()-1e-12))/1000
            assert p == result["rank"][axis, 0]

    # Randomly swap the two clock labels independently in each paired chunk.
    observed = preference(stages)
    rng = np.random.default_rng(55032)
    signs = rng.integers(2, size=(999, sum(v.shape[1] for v in contrasts)))
    parts = np.split(signs, [contrasts[0].shape[1]], axis=1)
    null = sum(np.where(mask[:, None, :], v, -v).mean(2)
               for mask, v in zip(parts, contrasts))/2
    measured = sum(v.mean(1) for v in contrasts)/2
    pvalue = (1+(null >= measured-1e-12).sum(0))/1000
    np.testing.assert_array_equal(pvalue, [observed["sap_rank"], observed["pdc_rank"]])


def paired_check(data):
    previous = pd.read_csv(ORIGINAL/"timing.csv")
    old = previous[previous.case == "barycentric"]
    assert len(old) == 36 and old.blind.sum() == 0
    for s, item in data.items():
        x, t, elapsed, meta, geo = item
        seq = np.arange(t.size).reshape(t.shape)
        for i in range(36):
            # Previous recipe. First find the whole cadence in the shifted grid.
            labels = np.random.default_rng([68831, i, s]).integers(2, size=t.size//36+8)
            def mask(q):
                shifted = q-i
                return (shifted % 6//3 != (labels[shifted//36+1]+shifted//6) % 2).astype(float)
            z = seq+t/2000.
            k = np.floor(z).astype(int)
            fraction = (1.-(z-k))*mask(k)+(z-k)*mask(k+1)
            expected = x*(1.-np.array([.02*meta.crowd, .02])[:, None, None]*fraction)
            actual = inject(item, s, "paired", .02, 0, i)
            np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-9, equal_nan=True)


def replays(data):
    df = pd.read_csv(HERE/"replays.csv")
    assert len(df) == 36*len(list(settings()))
    table("sensitivity", summary(df))
    for j, (mode, depth, ppm) in enumerate(settings()):
        chosen = df[(df["mode"] == mode) & (df.depth == depth) & (df.ppm == ppm)]
        assert chosen.trial.tolist() == list(range(36))
        assert np.all(chosen.true_s//20 == chosen.trial)
        assert np.all(chosen.arrival == chosen[["pass53", "pass54", "pass55"]].all(axis=1))
        assert np.all(chosen.distinct == (chosen.arrival & chosen.preference))
        k = (11*j+2) % 36
        check = pd.DataFrame([replay(data, mode, depth, ppm, k)])
        pd.testing.assert_frame_equal(check, chosen.iloc[[k]].reset_index(drop=True),
                                      check_dtype=False, check_exact=False, atol=1e-9, rtol=1e-9)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="also check all cached FITS exposures")
    parser.add_argument("--fetch", action="store_true", help="cache and check missing raw products")
    parser.add_argument("--all", action="store_true", help="also recompute every injected replay")
    args = parser.parse_args()
    for f, names in [("plan", DESIGN), ("calibration_lock", CALIBRATED), ("results_lock", FINAL)]:
        pin(f+".json", names)
    data = prepare()
    phase_check(data)
    paired_check(data)
    replays(data)
    if args.raw or args.fetch:
        controls(data, fetch=args.fetch)
    if args.all:
        calibrate(data)
    observe(data)
    print("Verified arrival-time and camera scans, injection geometry, rotations and sensitivity.")

