"""Retain the original four intensity means and a pre-pulse control pair."""

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from sampling import CACHE, HERE, rows, up

sys.path.insert(0, str(HERE.parents[2]))
from pulsekeys.reference.data.reduce import BOUNDS, LABELS, Excluded, decode, require
from pulsekeys.response.extract import choose_gates


def control_start(windows, a):
    """First pre-pulse bin, with both windows off and 16 bins clear of the main pulse."""
    off = np.zeros(1024, dtype=bool)
    for left, right in np.ceil(np.asarray(windows["off"]) * 1024).astype(int):
        if right < left:
            right += 1024
        off[np.arange(left, right) % 1024] = True
    candidates = np.arange(max(0, a - 16 - 128 + 1))
    bad = np.r_[0, (~off).cumsum()]
    starts = candidates[
        (bad[candidates + 32] == bad[candidates])
        & (bad[candidates + 128] == bad[candidates + 96])
    ]
    if not len(starts):
        return None
    return int(starts[np.argmin(abs(starts - (a - 192)))])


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
        control_sha256="",
    )
    gate = dict(
        name=name,
        utc=source["utc"],
        period_s="",
        available=source["rotations"],
        status="eligible",
        **dict.fromkeys(BOUNDS, ""),
        control_start="",
    )
    try:
        intensity, windows, period = decode(source, raw)
    except Excluded as exc:
        catalog.update(status="excluded", reason=str(exc))
        gate["status"] = str(exc)
        return catalog, gate, None, None
    catalog.update(
        period_s=period, on=json.dumps(windows["on"]), off=json.dumps(windows["off"])
    )
    gate["period_s"] = period
    try:
        bounds = choose_gates(windows)
    except ValueError as exc:
        gate["status"] = str(exc)
        return catalog, gate, None, None
    for label, (start, stop) in zip(LABELS, bounds):
        gate[label + "_start"] = start
        gate[label + "_stop"] = stop
    a = np.column_stack(
        [intensity[:, start:stop].mean(1, dtype=np.float64) for start, stop in bounds]
    )
    if not np.isfinite(a).all():
        gate["status"] = "nonfinite_gate"
        return catalog, gate, None, None
    a = np.ascontiguousarray(a, dtype="<f8")
    catalog["gate_sha256"] = hashlib.sha256(a.tobytes()).hexdigest()
    start = control_start(windows, bounds[0][0])
    control = None
    if start is not None:
        gate["control_start"] = start
        control = np.ascontiguousarray(
            np.column_stack(
                [
                    intensity[:, i : i + 32].mean(1, dtype=np.float64)
                    for i in (start, start + 96)
                ]
            ),
            dtype="<f8",
        )
        require(np.isfinite(control).all(), "nonfinite control")
        catalog["control_sha256"] = hashlib.sha256(control.tobytes()).hexdigest()
    return catalog, gate, a, control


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
    catalog, gates, arrays, controls = [], [], {}, {}
    for key in sorted(found):
        row, gate, a, control = found[key]
        catalog.append(row)
        gates.append(gate)
        if a is not None:
            arrays[key] = a
        if control is not None:
            controls[key] = control
    up.write_verified(table, catalog, tuple(catalog[0]))
    up.write_verified(HERE / "gates.csv", gates, tuple(gates[0]))
    save_or_compare(HERE / "controls.npz", controls)
    save_or_compare(HERE / "windows.npz", arrays)
    print(
        len(arrays),
        "eligible,",
        sum(map(len, arrays.values())),
        "rotations,",
        len(controls),
        "controls",
    )


def save_or_compare(path, arrays):
    if path.exists():
        with np.load(path, allow_pickle=False) as old:
            require(old.files == list(arrays), "rebuilt source list differs")
            for key, a in arrays.items():
                require(np.array_equal(a, old[key]), f"{key} rebuilt windows differ")
    else:
        temp = path.with_suffix(".tmp")
        with temp.open("wb") as stream:
            np.savez_compressed(stream, **arrays)
        temp.replace(path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?", default=CACHE)
    parser.add_argument(
        "--watch", action="store_true", help="Process ranges as downloads finish"
    )
    args = parser.parse_args()
    main(args.cache, args.watch)
