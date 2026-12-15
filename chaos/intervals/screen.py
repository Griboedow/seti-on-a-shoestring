"""A displaced tent map in pulse spacings, independently tested on later visits."""
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE))
from pairs import envelopes

SCALES = (16, 24, 32, 48, 64)
FILES = ("protocol.md", "screen.py", "recovery.py", "../pairs.py",
         "../archive.csv", "../extension/archive.csv", "../manifest.csv",
         "../extension/manifest.csv", "discovery.csv", "forecasts.csv")


def read(path):
    with (HERE / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def csv_out(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def hashes():
    return {f: hashlib.sha256((HERE / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in FILES}


def locked():
    if hashes() != json.loads((HERE / "lock.json").read_text()):
        raise ValueError("Check frozen discovery, protocol and code hashes")


def groups():
    i = 0
    for base in (BASE, BASE / "extension"):
        rows = read(base / "archive.csv")
        headers = {r["key"]: r for r in read(base / "manifest.csv")}
        for j in range(0, len(rows), 6):
            scans = rows[j:j+6]
            star = scans[0]["source"]
            assert len(scans) == 6 and all((r["source"] == star) == (k % 2 == 0)
                                            for k, r in enumerate(scans))
            assert all(headers[r["key"]]["md5"] == r["md5"] for r in scans)
            yield i, star, base, [headers[r["key"]] for r in scans]
            i += 1


def load(base, hdr, reduced_hash=None):
    """Use the source array for the primary test. Reuse checked reductions for injections."""
    key = hdr["key"]
    reduced = base / "scratch" / (key + "_reduced.npz")
    if reduced_hash and reduced.exists():
        with np.load(reduced, allow_pickle=False) as data:
            x = data["x"]
    else:
        raw = base / "scratch" / (key + ".npy")
        if hashlib.sha256(raw.read_bytes()).hexdigest() != hdr["sha256"]:
            raise ValueError("Changed source " + key)
        x = envelopes(np.load(raw, allow_pickle=False))["quantized"][0]
    assert x.shape == (4, 32, 2048)
    digest = hashlib.sha256(x.tobytes()).hexdigest()
    if reduced_hash and reduced_hash != digest:
        raise ValueError("Changed reduction " + key)
    return x, digest


def interval_hits(gaps, scale):
    a, b = gaps[..., :-1], gaps[..., 1:]
    valid = (a >= scale) & (a <= 2*scale) & (b >= scale) & (b <= 2*scale)
    # Work in tenths of a sample so the inclusive two-sample limit is exact.
    low = 10*scale + 7*(scale - np.abs(2*a - 3*scale))
    r0 = np.abs(10*b - low)
    r1 = np.abs(10*b - low - 3*scale)
    return valid & (np.minimum(r0, r1) <= 20), r1 < r0, 2*a >= 3*scale


def window(x, seed):
    peaks = find_peaks(x, height=4, distance=4)[0]
    result = np.zeros(len(SCALES), dtype=int)
    if len(peaks) < 14:
        return len(peaks), result
    gaps = np.diff(peaks)
    for k, scale in enumerate(SCALES):
        hit, upper, right = interval_hits(gaps, scale)
        if hit.sum() * 10 < 7 * len(hit):
            continue
        if min((hit & flag).sum() for flag in (upper, ~upper, right, ~right)) < 3:
            continue
        rng = np.random.default_rng([*seed, k])
        mixed = rng.permuted(np.broadcast_to(gaps, (99, len(gaps))), axis=1)
        if hit.sum() > interval_hits(mixed, scale)[0].sum(axis=1).max():
            result[k] = hit.sum()
    return len(peaks), result


def tile_score(x, seq, scan, tile):
    scores = np.zeros((4, len(SCALES)), dtype=int)
    valid = np.isfinite(x).all(axis=1)
    counts = np.zeros(4, dtype=int)
    for w in np.flatnonzero(valid):
        counts[w], scores[w] = window(x[w], (715, seq, scan, tile, int(w)))
    return valid.sum() >= 3, (scores > 0).sum(0), scores.sum(0), counts, valid


def scores(x, seq, scan):
    return tuple(np.stack(a) for a in zip(*(tile_score(x[:, t], seq, scan, t)
                                            for t in range(32)), strict=True))


def select(valid, matches, hits):
    ok = valid[:2].all(0)[:, None] & (matches[0] >= 2) & (matches[1] == 0)
    if not ok.any():
        return None
    return max(map(tuple, np.argwhere(ok)), key=lambda p: (matches[0][p], hits[0][p]))


def decision(valid, matches, cell):
    if cell is None:
        return "no forecast"
    t, k = cell
    if not valid[:, t].all():
        return "coverage"
    if np.all(matches[::2, t, k] >= 2) and np.all(matches[1::2, t, k] == 0):
        return "pass"
    return "failed"


def coverage_mask(a):
    return format(sum(int(flag) << t for t, flag in enumerate(a)), "08x")


def run(discovery):
    if not discovery:
        locked()
        forecasts = read("forecasts.csv")
        early = read("discovery.csv")
    details, summary = [], []
    for i, star, base, headers in groups():
        obs = []
        for j in (range(2) if discovery else range(2, 6)):
            hdr = headers[j]
            x, reduction = load(base, hdr)
            good, mat, hits, counts, valid = scores(x, i, j)
            obs.append((good, mat, hits))
            details.append(dict(sequence=i, target=star, key=hdr["key"], scan=j,
                                direction="ON" if j % 2 == 0 else "OFF",
                                usable=int(valid.sum()), tile_mask=coverage_mask(good),
                                peaks=int(counts.sum()), max_peaks=int(counts.max()),
                                trains=int((counts >= 14).sum()), matches=int(mat.sum()),
                                repeat_cells=int((mat >= 2).sum()), reduction_sha256=reduction))
        good, mat, hits = (np.stack(col) for col in zip(*obs, strict=True))
        entry = dict(sequence=i, target=star, first_key=headers[0]["key"])
        if discovery:
            cell = select(good, mat, hits)
            entry.update(eligible=int(good.all(0).sum()), tile="" if cell is None else cell[0],
                         scale="" if cell is None else SCALES[cell[1]])
        else:
            row = forecasts[i]
            assert row["first_key"] == entry["first_key"]
            cell = None if row["tile"] == "" else (int(row["tile"]), SCALES.index(int(row["scale"])))
            masks = [int(a["tile_mask"], 16) for a in early[2*i:2*i+2]]
            joint = masks[0] & masks[1] & int(coverage_mask(good.all(0)), 16)
            entry.update(eligible=joint.bit_count(), all_scan_mask=format(joint, "08x"),
                         tile=row["tile"], scale=row["scale"],
                         matches="" if cell is None else " ".join(map(str, mat[:, cell[0], cell[1]])),
                         outcome=decision(good, mat, cell))
        summary.append(entry)
    csv_out("discovery.csv" if discovery else "later.csv", details)
    csv_out("forecasts.csv" if discovery else "validation.csv", summary)
    if discovery:
        path = HERE / "lock.json"
        if path.exists():
            locked()
        else:
            path.write_text(json.dumps(hashes(), indent=2) + "\n", encoding="utf-8")
    print("scans", len(details), "cells", sum(r["usable"] for r in details),
          "trains", sum(r["trains"] for r in details), "matches", sum(r["matches"] for r in details),
          "forecasts", sum(r["tile"] != "" for r in summary))


if __name__ == "__main__":
    if sys.argv[1:] not in (["discover"], ["validate"]):
        raise SystemExit("Run screen.py discover, then screen.py validate")
    run(sys.argv[1] == "discover")
