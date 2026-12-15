"""Reduce native Stokes windows to small, auditable integer counts."""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
SAMPLE = list(csv.DictReader((HERE.parent / "data/sample.csv").open()))
W = 96
WIDTHS = (1, 2, 4)
GRIDS = [(w, o) for w in WIDTHS for o in range(6 * w)]
FRAMES = np.array([W // (6 * w) - 1 for w, _ in GRIDS])


class Ineligible(ValueError):
    """The gates or measurements do not support the frozen test."""


def select_gates(meta):
    edges = lambda k: np.ceil(1024 * np.asarray(meta["windows"][k])).astype(int)
    valid = [(l, r) for l, r in edges("on") if 0 <= l < r <= 1024]
    if not valid:
        raise Ineligible("no non-wrapping on gate")
    l, r = max(valid, key=lambda lr: lr[1] - lr[0])
    on = int(np.clip((l + r - W) // 2, 0, 1024 - W))
    mask = np.zeros(1024, bool)
    for left, right in edges("off"):
        mask[np.arange(left, right + (1024 if right < left else 0)) % 1024] = True
    mask[on:on+W] = False
    options = np.flatnonzero(np.convolve(mask, np.ones(W, int), mode="valid") == W)
    if not len(options):
        raise Ineligible("no disjoint 96-bin off gate")
    distance = np.abs((options - on) % 1024 - 512)
    return on, int(options[distance.argmin()])


def determinant(a, b, c):
    return (a[..., 0]*(b[..., 1]*c[..., 2] - b[..., 2]*c[..., 1])
            + a[..., 1]*(b[..., 2]*c[..., 0] - b[..., 0]*c[..., 2])
            + a[..., 2]*(b[..., 0]*c[..., 1] - b[..., 1]*c[..., 0]))


def handed(x, w):
    # Positive scaling by the slot width leaves the sign unchanged.
    if w == 1:
        v = x
    else:
        v = sum(x[:, j:W-w+j+1] for j in range(w))
    d = determinant(v[:, :-2*w], v[:, w:-w], v[:, 2*w:])
    return np.sign(d).astype(np.int8)


def reduce_gate(x):
    """Return [64 blocks, 42 grids, 2 counts] and number of tied triples."""
    assert x.shape == (len(x), W, 3) and len(x) % 128 == 0
    x = x.astype(np.float64, copy=False)
    if not np.isfinite(x).all() or (np.ptp(x, axis=(0, 1)) == 0).any():
        raise Ineligible("invalid or constant Stokes component")
    chunks, ties = [], 0
    for w in WIDTHS:
        h = handed(x, w)
        k = (W // (6*w) - 1) * (6*w)
        a, b = h[:, :k], h[:, 3*w:3*w+k]
        levels = a*b
        ties += int((levels == 0).sum())
        pair = (a[::2] - a[1::2]) * (b[::2] - b[1::2])
        raw, delta = [v.reshape(64, -1, 6*w).sum(1, dtype=np.int32)
                      for v in (levels, pair)]
        chunks.append(np.stack((raw, delta), axis=-1))
    counts = np.concatenate(chunks, axis=1)
    if ties == len(x)*sum(FRAMES):
        raise Ineligible("no nondegenerate triples")
    assert np.abs(counts).max() < 32768
    return counts.astype(np.int16), ties


def windows(a, meta):
    n = len(a) // 128 * 128
    if n < 512:
        raise Ineligible("fewer than 512 rotations")
    if a.shape[1:] != (4, 1024):
        raise Ineligible("incomplete IQUV")
    on, off = select_gates(meta)
    return n, (on, off), [np.moveaxis(a[:n, 1:, l:l+W], 1, -1) for l in (on, off)]


def reduce_source(name, cache):
    from data.census import read_stack
    a, meta = read_stack(name, cache)
    n, gates, series = windows(a, meta)
    c, t = zip(*(reduce_gate(x) for x in series))
    return dict(name=name, rotations=len(a), used=n, on=gates[0], off=gates[1],
                period_s=float(meta['period_s']), ties_on=t[0], ties_off=t[1]), np.stack(c)


def extract(cache, partial=False):
    from data.census import available
    directory = cache.parent / "signs"
    directory.mkdir(exist_ok=True)
    present = set(available(cache))
    meta, arrays, skipped = [], [], []
    for row in sorted(SAMPLE, key=lambda r: r["name"]):
        name = row["name"]
        if name not in present:
            skipped.append(dict(name=name, reason="unavailable or rejected in shared census"))
            continue
        target = directory / (name + ".npz")
        if not target.exists():
            try:
                info, counts = reduce_source(name, cache)
            except Ineligible as exc:
                skipped.append(dict(name=name, reason=str(exc)))
                continue
            np.savez_compressed(target, info=json.dumps(info), counts=counts)
        with np.load(target, allow_pickle=False) as doc:
            meta.append(json.loads(str(doc["info"])))
            arrays.append(doc["counts"])
    print("Sources reduced", len(meta), "remaining or ineligible", len(skipped), flush=True)
    if partial:
        return
    if not arrays:
        raise RuntimeError("No measurements")
    # Gate indices and count files retain input ordering by pulsar name.
    np.savez_compressed(HERE / "measurements.npz", counts=np.stack(arrays),
                        names=np.array([r['name'] for r in meta]))
    (HERE / "exposure.json").write_text(json.dumps(
        dict(sources=meta, excluded=skipped), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cache", type=Path)
    parser.add_argument("--partial", action="store_true", help="Cache new reductions only")
    opt = parser.parse_args()
    extract(opt.cache, opt.partial)
