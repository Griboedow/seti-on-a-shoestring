"""Calibrate one PSRFITS stack in RAM and keep four intensity means per rotation."""

import argparse
import hashlib
import io
import json
import sys
import time
from pathlib import Path

import numpy as np
from astropy.io import fits
from sampling import CACHE, HERE, rows, up

sys.path.insert(0, str(HERE.parents[2]))
from pulsekeys.deep.data.census import _members, require
from pulsekeys.response.extract import choose_gates

LABELS = ("pulse", "baseline", "early", "late")
BOUNDS = tuple(f"{label}_{edge}" for label in LABELS for edge in ("start", "stop"))


class Excluded(ValueError):
    """Native data or metadata fail a quality requirement."""


def quality(test, reason):
    if not test:
        raise Excluded(reason)


def decode(row, raw):
    """Read each member once. Drop Q/U/V after the shared quality checks."""
    name, n = row["name"], int(row["rotations"])
    intensity = np.empty((n, 1024), dtype=np.float32)
    times = np.full(n, np.nan)
    meta = None
    starts = []
    for fn, body in _members(io.BytesIO(raw), len(raw)):
        require(f"/{name}/{row['utc']}/1284/single/" in fn, "path mismatch")
        if fn.endswith("/pipeline_info.json"):
            require(meta is None, "duplicate metadata")
            meta = json.loads(body)
        if not fn.endswith(".spCF"):
            continue
        first, last = map(int, fn[:-5].rsplit("_", 1)[1].split("-"))
        sl = slice(first, last + 1)
        require(
            0 <= first <= last < n and np.isnan(times[sl]).all(),
            "bad or overlapping bundle",
        )
        starts.append(first)
        with fits.open(io.BytesIO(body), memmap=False) as hd:
            h, sub = hd[0].header, hd["SUBINT"]
            d = sub.data
            quality(sub.header["POL_TYPE"].strip() == "IQUV", "wrong polarizations")
            quality(np.all(d["DAT_WTS"] > 0), "flagged rotation")
            quality(
                d["DATA"].shape == (last - first + 1, 4, 1, 1024),
                "wrong profile dimensions",
            )
            times[sl] = (
                h["STT_IMJD"] * 86400.0 + h["STT_SMJD"] + h["STT_OFFS"] + d["OFFS_SUB"]
            )
            st = d["DATA"][:, :, 0, :].astype(np.float32)
            st *= d["DAT_SCL"][:, :, None]
            st += d["DAT_OFFS"][:, :, None]
            quality(np.isfinite(st).all(), "nonfinite profile")
            intensity[sl] = st[:, 0]
    require(
        len(starts) == int(row["bundles"])
        and int(starts != sorted(starts)) == int(row["reordered"]),
        "bundle list mismatch",
    )
    require(
        meta is not None
        and meta["psr"]["name"] == name
        and meta["input_data"]["utc"] == row["utc"],
        "metadata mismatch",
    )
    require(
        n == meta["npulses"] and np.isfinite(times).all(), "rotation count mismatch"
    )
    dt = np.diff(times)
    period = float(np.median(dt))
    quality(period > 0 and np.max(np.abs(dt / period - 1)) < 0.01, "sample timing gap")
    for tag in ("on", "off"):
        mask = np.asarray(meta["windows"][tag], float)
        quality(
            mask.size
            and mask.ndim == 2
            and mask.shape[1] == 2
            and np.isfinite(mask).all(),
            "missing or invalid gates",
        )
    return intensity, meta["windows"], period


def reduce_one(cache, source, expected):
    name = source["name"]
    raw = (cache / (name + ".segment")).read_bytes()
    require(len(raw) == int(source["end"]) - int(source["start"]), "wrong range size")
    sha = hashlib.sha256(raw).hexdigest()
    if expected:
        require(sha == expected[name]["sha256"], f"{name} checksum mismatch")
    catalog = dict(
        source,
        sha256=sha,
        status="ok",
        reason="",
        period_s="",
        on="",
        off="",
        gate_sha256="",
    )
    gate = dict(
        name=name,
        utc=source["utc"],
        period_s="",
        available=source["rotations"],
        status="eligible",
        **dict.fromkeys(BOUNDS, ""),
    )
    try:
        intensity, windows, period = decode(source, raw)
    except Excluded as exc:
        catalog.update(status="excluded", reason=str(exc))
        gate["status"] = str(exc)
        return catalog, gate, None
    catalog.update(
        period_s=period, on=json.dumps(windows["on"]), off=json.dumps(windows["off"])
    )
    gate["period_s"] = period
    try:
        bounds = choose_gates(windows)
    except ValueError as exc:
        gate["status"] = str(exc)
        return catalog, gate, None
    for label, (start, stop) in zip(LABELS, bounds):
        gate[label + "_start"] = start
        gate[label + "_stop"] = stop
    a = np.column_stack(
        [intensity[:, start:stop].mean(1, dtype=np.float64) for start, stop in bounds]
    )
    if not np.isfinite(a).all():
        gate["status"] = "nonfinite_gate"
        return catalog, gate, None
    a = np.ascontiguousarray(a, dtype="<f8")
    catalog["gate_sha256"] = hashlib.sha256(a.tobytes()).hexdigest()
    return catalog, gate, a


def main(cache, watch=False):
    sample = rows(HERE / "sample.csv")
    table = HERE / "catalog.csv"
    expected = {r["name"]: r for r in rows(table)} if table.exists() else {}
    found = {}
    while len(found) < len(sample):
        for r in sample:
            name = r["name"]
            if name in found or not (cache / (name + ".segment")).is_file():
                continue
            found[name] = reduce_one(cache, r, expected)
            print(len(found), name, found[name][1]["status"], flush=True)
        if len(found) == len(sample):
            break
        if not watch:
            raise ValueError(f"{len(sample) - len(found)} missing segments")
        time.sleep(2)
    catalog, gates, arrays = [], [], {}
    for key in sorted(found):
        row, gate, a = found[key]
        catalog.append(row)
        gates.append(gate)
        if a is not None:
            arrays[key] = a
    up.write_verified(table, catalog, tuple(catalog[0]))
    up.write_verified(HERE / "gates.csv", gates, tuple(gates[0]))
    path = HERE / "windows.npz"
    if path.exists():
        with np.load(path, allow_pickle=False) as old:
            require(old.files == list(arrays), "rebuilt source list differs")
            for key, a in arrays.items():
                require(np.array_equal(a, old[key]), f"{key} rebuilt windows differ")
    else:
        np.savez_compressed(path, **arrays)
    print(len(arrays), "eligible,", sum(map(len, arrays.values())), "rotations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?", default=CACHE)
    parser.add_argument(
        "--watch", action="store_true", help="Process ranges as downloads finish"
    )
    args = parser.parse_args()
    main(args.cache, args.watch)
