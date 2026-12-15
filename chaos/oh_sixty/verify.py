"""Replay all ranks, controls and injections. Optionally require the cached GUPPI bytes."""
import sys
import numpy as np
import pandas as pd

from blocks import (ROOT, OLD, SEQ, SLOT, K, FIELDS,
                    grid, check, rows, pin, raw)
from run import run, OUTPUTS
from windows import capture, series, TRACKS, triple, FREQ


def accounting():
    meta = rows("files.csv")
    quality = pd.read_csv(ROOT / "quality.csv")
    manifest = rows("ranges.csv")
    old = rows(OLD / "files.csv")
    check(len(manifest) == 2232 and len(meta) == 18, "Unexpected file count")
    for field in FIELDS:
        spans = []
        base = (6*128+16)*516608
        for seq in SEQ:
            source, = [v for v in meta if v["target"] == field and int(v["seq"]) == seq]
            ledger = [v for v in manifest if v["id"] == source["id"]]
            check(len(ledger) == 124, "Missing range")
            for k, (header, channel) in zip(K, zip(ledger[::2], ledger[1::2]), strict=True):
                addr = (33062912 + 6400)*k
                pos = addr + 6400 + 7*(33062912//64)
                check((int(header["first"]), int(header["last"])) == (addr, addr+6399)
                      and (int(channel["first"]), int(channel["last"])) == (pos, pos+516607),
                      "Channel offset mismatch")
                check(int(header["packet"])*32 == (128*seq+k)*516608, "Packet count error")
            y, = quality[(quality.seq == seq) & (quality.field == field)].itertuples()
            offset = int(ledger[0]["packet"])*32
            abs_start = offset + y.skipped
            check(y.sample == abs_start == base + y.slot*131072 and
                  y.phase == y.slot % 60 and abs(y.start_s - abs_start/2929687.5) <= 1e-9,
                  "Wrong clock phase")
            spans.append((offset, offset+62*516608))
        for v in old:
            if v["target"] == field:
                base_old = (int(v["seq"])*128+16)*516608
                spans.append((base_old, base_old+64*516608))
        spans.sort()
        check(all(a[1] <= b[0] for a,b in zip(spans, spans[1:])), "Overlapping intervals")
    check(grid(12)[2] == 3027 and SLOT*60/raw.FS == 2.68435456, "Clock mismatch")
    check(len(set(FREQ.ravel())) == 24, "Frequency bins reused")


def rho(a, b):
    return float(np.corrcoef(a.astype(float), b.astype(float))[0,1])


def folded(segments, shifts):
    bins = [[] for _ in range(60)]
    for seg, shift in zip(segments, shifts, strict=True):
        for i, z in enumerate(seg):
            bins[(i + shift) % 60].append(z)
    return np.stack([np.mean(q, axis=0) for q in bins])


def independent():
    data = capture()
    original, fresh = series(data)
    sys.path.insert(0, str(ROOT.parent / "repeat_sky"))
    from phases import maser
    for stage, x, ctrl in maser():
        for j,q in enumerate([x, *ctrl]):
            np.testing.assert_array_equal(original[stage][:,j], q)
    old = pd.read_csv(ROOT / "old_scores.csv")
    for stage in "ABC":
        y = original[stage][:,0].imag > 0
        scores = [np.sqrt(len(y)-p)*min(rho(y[:-p,j], y[p:,j]) for j in (0,1))
                  for p in range(16,129)]
        row = old[old.stage == stage].iloc[0]
        check(np.argmax(scores) + 16 == int(row.best), "Original winner")
        np.testing.assert_allclose([max(scores), scores[60-16]], [row.best_score, row.score60],
                                   rtol=0, atol=1e-10)
    held = pd.read_csv(ROOT / "heldout.csv").set_index("track")
    for j,key in enumerate(TRACKS):
        target = held.loc[key]
        y = fresh[:,:,j].imag > 0
        means = np.mean([[rho(v[:-60,k], v[60:,k]) for k in (0,1)] for v in y], axis=0)
        np.testing.assert_allclose(means, [target.r0, target.r1], rtol=0, atol=1e-10)
        before = folded([original[s][:,j].imag > 0 for s in "BC"], [0, 3027])
        after = folded(y, [int(np.ceil((seq-6)*504.5)) for seq in SEQ])
        directions = [rho(before[:,1-k], after[:,k]) for k in (0,1)]
        np.testing.assert_allclose(directions, [target.transfer0, target.transfer1],
                                   rtol=0, atol=1e-10)
    # A gain phase affine in frequency cancels. An electronic shift only at the
    # four central bins has exactly the same effect as the simulated central signal.
    c = data["cross"][:,0,:,0]
    phase = np.random.default_rng(609).uniform(-1,1, size=(*c.shape[:2],1))
    common = np.exp(1j*phase*(1+.1*np.arange(12)))
    np.testing.assert_allclose(triple(c*common), triple(c), rtol=0, atol=1e-12)
    changed = c.copy()
    changed[...,4:8] *= np.exp(-1j*phase)
    np.testing.assert_allclose(triple(changed), triple(c)*np.exp(2j*phase), rtol=0, atol=1e-12)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization")
    pin("results.json", OUTPUTS)
    accounting()
    independent()
    run(raw="--raw" in sys.argv)
    print("Verified raw offsets, clock alignment, original selectors, both nulls and all replays.")
