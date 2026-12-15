"""Check sensitivity to local spin and peak re-acquisition on thinned photons."""
import sys
import hashlib
import numpy as np
import pandas as pd
from astropy.io import fits
from archive import HERE, SCR, pin, save, compare
from fold import P0, reduce_block
from test_words import W, streams, block_score, evaluate

DEPTHS = [.10, .20, .40]
TRIALS = 8
INPUTS = ["audit.md", "audit.py", "lock.json"] + [
    f"{s}_{name}" for s in "BCD" for name in ("manifest.csv", "blocks.csv", "pulses.npz", "scores.csv")
] + ["injections.csv", "controls.csv", "omnibus.csv"]


def triple(hist):
    x = hist.astype(int)
    a, b = x[..., 2:6].sum(2), x[..., 10:14].sum(2)
    return np.stack((a, b, x.sum(2)-a-b), axis=2)


def summary(x):
    a, n, _ = block_score(streams(x[None]))
    return np.r_[a[0], n]


def observations(obsid, digest):
    f = SCR/f"{obsid}.evt.gz"
    assert hashlib.sha256(f.read_bytes()).hexdigest() == digest
    with fits.open(f, memmap=False) as ff:
        h = ff["EVENTS"]
        keep = (h.data["PI"] >= 100) & (h.data["PI"] < 1000)
        g = ff["GTI"]
        intervals = np.column_stack((g.data["START"], g.data["STOP"])) + g.header.get("TIMEZERO", 0)
        return (intervals, h.data["TIME"][keep]+h.header.get("TIMEZERO", 0),
                h.data["DET_ID"][keep].astype(int) % 2)


def audit_block(block, hist, intervals, t, parity, rng):
    start, stop, nominal = block.start, block.stop, P0[block.name]
    # Recreate exact limits from GTIs. Rounded CSV times move a few edge photons.
    a, b = intervals[block.gti]
    edges = np.linspace(a, b, int(np.ceil((b-a)/(160*nominal)))+1)
    k = np.argmin(abs(edges-start))
    start, stop = edges[k:k+2]
    assert abs(start-block.start) < 1e-5 and abs(stop-block.stop) < 1e-5
    l, r = np.searchsorted(t, (start, stop))
    times, det = t[l:r], parity[l:r]
    fit, original = reduce_block(times, det, start, stop, nominal)
    np.testing.assert_array_equal(hist, original)
    p, zero = fit["period"], fit["phase_shift"]
    u = (times-start)/p-zero
    cycle = np.floor(u).astype(int)
    gate = np.flatnonzero(((u-cycle) >= .125) & ((u-cycle) < .375))
    idx = cycle[gate]
    base = triple(hist)
    results = np.zeros((TRIALS, len(DEPTHS), 19))
    for k in range(TRIALS):
        frame = idx-rng.integers(4)
        signs = 2*rng.integers(2, size=len(hist)//4+5)-1
        shade = signs[1+frame//4]*W[frame % 4] < 0
        uniform = rng.random(len(gate))
        for j, depth in enumerate(DEPTHS):
            omitted = gate[shade & (uniform < depth)]
            keep = np.ones(len(times), dtype=bool)
            keep[omitted] = False
            affected = omitted[(cycle[omitted] >= 0) & (cycle[omitted] < len(hist))]
            removed = np.bincount(2*cycle[affected]+det[affected], minlength=2*len(hist))
            fixed = base.copy()
            fixed[:, :, 0] -= removed.reshape(-1, 2)
            assert fixed.min() >= 0
            results[k, j, :9] = summary(fixed)
            new, shifted = reduce_block(times[keep], det[keep], start, stop, nominal)
            if new["usable"]:
                results[k, j, 9:18] = summary(triple(shifted))
                err = (stop-start)/2*(1/new["period"]-1/p)+zero-new["phase_shift"]
                results[k, j, 18] = abs((err+.5) % 1-.5)
    return results


def run():
    output = {}
    for stage in "BCD":
        frame = pd.read_csv(HERE/f"{stage}_blocks.csv")
        all_counts = np.load(HERE/f"{stage}_pulses.npz")["pulses"]
        for visit in pd.read_csv(HERE/f"{stage}_manifest.csv").itertuples():
            rows = frame[(frame.usable == 1) & (frame.obsid == visit.obsid)]
            intervals, times, det = observations(visit.obsid, visit.sha256)
            rng = np.random.default_rng(2026+visit.obsid)
            output[str(visit.obsid)] = np.stack([
                audit_block(b, all_counts[b.offset:b.offset+b.spins], intervals, times, det, rng)
                for b in rows.itertuples()])
            print(visit.obsid, "finished", flush=True)
    return output


def count(a):
    rows = [(x[None, :8], int(x[8]), None) for x in a if x[8] > 0]
    return int(evaluate(rows).passes.iloc[0]) if rows else 0


def collect(data):
    rows = []
    for obsid in data:
        z = data[obsid]
        for j, depth in enumerate(DEPTHS):
            block = z[:, :, j]
            old = sum(count(a[:, :9]) for a in block.transpose(1, 0, 2))
            new = sum(count(a[:, 9:18]) for a in block.transpose(1, 0, 2))
            w = block[:, :, 17]
            rows.append(dict(obsid=int(obsid), depth=depth, trials=TRIALS, fixed=old, reacquired=new,
                             lost_blocks=int((w == 0).sum()), blocks=w.size,
                             midpoint_error=np.average(block[:, :, 18], weights=w),
                             within_one_bin=np.average(block[:, :, 18] <= 1/16, weights=w)))
    return pd.DataFrame(rows)


def replay(check=False):
    pin("audit_lock.json", INPUTS, not check)
    file = HERE/"audit_blocks.npz"
    data = run()
    if not check and not file.exists():
        np.savez_compressed(file, **data)
    with np.load(file) as saved:
        assert set(data) == set(saved)
        for key in saved:
            np.testing.assert_allclose(data[key], saved[key], atol=1e-10)
    totals = collect(data)
    (compare if check else save)("audit", totals)
    print(totals.round(4).to_string(index=False))


if __name__ == "__main__":
    replay()


