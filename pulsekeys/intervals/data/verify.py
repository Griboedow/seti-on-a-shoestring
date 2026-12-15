"""Audit the sample, selection cuts and reduced data offline. Optionally check raw ranges."""

import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from sampling import BASE, HERE, rows, up

sys.path.insert(0, str(HERE.parents[2]))
from pulsekeys.reference.data.fetch import digest
from pulsekeys.response.extract import choose_gates


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def manual_control(off_mask, a):
    """Enumerate pairs directly, independent of the cumulative-sum implementation."""
    off = set()
    for lo, hi in off_mask:
        left, right = math.ceil(lo * 1024), math.ceil(hi * 1024)
        if right < left:
            right += 1024
        off.update(i % 1024 for i in range(left, right))
    candidates = []
    for start in range(a - 16 - 128 + 1):
        if all(start + j in off and start + 96 + j in off for j in range(32)):
            candidates.append(start)
    return min(candidates, key=lambda x: (abs(x - (a - 192)), x), default=None)


def audit(cache=None):
    selected, catalog, gates = (
        rows(HERE / (stem + ".csv")) for stem in ("sample", "catalog", "gates")
    )
    archives = {r["archive"]: r for r in rows(BASE / "archives.csv")}
    earlier = {
        r["name"]
        for r in rows(BASE / "sample.csv")
        + rows(BASE.parent / "deep/data/sample.csv")
        + rows(BASE.parent / "reference/data/sample.csv")
    }
    names = [r["name"] for r in selected]
    check(len(selected) == len(catalog) == len(gates) == 127, "sample size")
    check(
        names == sorted(set(names)) and not (earlier | up.EXCLUDED).intersection(names),
        "source reuse",
    )
    check(sum(int(r["rotations"]) for r in selected) == 83457, "rotation count")
    check(sum(int(r["bundles"]) for r in selected) == 348, "bundle count")
    check(
        sum(int(r["end"]) - int(r["start"]) for r in selected) == 669631860,
        "range size",
    )
    check({r["archive"] for r in selected} == set(archives), "missing archive")
    eligible = [r["name"] for r in gates if r["status"] == "eligible"]
    nr = seconds = 0
    control_names = [r["name"] for r in gates if r["control_start"]]
    with (
        np.load(HERE / "windows.npz", allow_pickle=False) as arrays,
        np.load(HERE / "controls.npz", allow_pickle=False) as controls,
    ):
        check(controls.files == control_names, "control keys or order differ")
        check(set(control_names) <= set(eligible), "control without eligible primary")
        check(arrays.files == eligible, "array keys or order differ")
        for source, r, gate in zip(selected, catalog, gates, strict=True):
            name = r["name"]
            n = int(r["rotations"])
            check(all(r[k] == v for k, v in source.items()), name)
            check(
                512 <= n <= 1023 and int(r["bundles"]) > 0 and r["reordered"] == "0",
                name,
            )
            check(
                0
                <= int(r["start"])
                < int(r["end"])
                <= int(archives[r["archive"]]["bytes"]),
                name,
            )
            check(re.fullmatch(r"[a-f0-9]{64}", r["sha256"]), name)
            if cache is not None:
                path = cache / (name + ".segment")
                check(path.stat().st_size == int(r["end"]) - int(r["start"]), name)
                check(digest(path) == r["sha256"], f"{name} raw SHA-256 mismatch")
            check(
                all(r[k] == gate[k] for k in ("name", "utc", "period_s"))
                and gate["available"] == r["rotations"],
                name,
            )
            check(bool(gate["control_start"]) == bool(r["control_sha256"]), name)
            if r["status"] == "excluded":
                check(
                    r["reason"]
                    and gate["status"] == r["reason"]
                    and not r["gate_sha256"],
                    name,
                )
                continue
            check(r["status"] == "ok" and not r["reason"], name)
            period = float(r["period_s"])
            check(math.isfinite(period) and period > 0, name)
            masks = {tag: json.loads(r[tag]) for tag in ("on", "off")}
            for mask in masks.values():
                check(
                    mask
                    and all(
                        len(w) == 2 and all(math.isfinite(v) for v in w) for w in mask
                    ),
                    name,
                )
            try:
                bounds = choose_gates(masks)
            except ValueError as exc:
                check(gate["status"] == str(exc) and not r["gate_sha256"], name)
                continue
            for label, (start, stop) in zip(
                ("pulse", "baseline", "early", "late"), bounds, strict=True
            ):
                check(
                    start == int(gate[label + "_start"])
                    and stop == int(gate[label + "_stop"]),
                    name,
                )
            check(gate["status"] == "eligible", name)
            a = arrays[name]
            check(
                a.shape == (n, 4)
                and a.dtype == np.dtype("<f8")
                and np.isfinite(a).all(),
                name,
            )
            check(
                hashlib.sha256(a.tobytes()).hexdigest() == r["gate_sha256"],
                f"{name} window SHA-256 mismatch",
            )
            start = manual_control(masks["off"], bounds[0][0])
            check(gate["control_start"] == ("" if start is None else str(start)), name)
            if start is not None:
                c = controls[name]
                check(
                    c.shape == (n, 2)
                    and c.dtype == np.dtype("<f8")
                    and np.isfinite(c).all(),
                    name,
                )
                check(
                    hashlib.sha256(c.tobytes()).hexdigest() == r["control_sha256"],
                    f"{name} control digest",
                )
            nr += n
            seconds += n * period
    print(
        f"Verified {len(selected)} targets, {len(eligible)} eligible, {len(control_names)} controls, {nr} rotations, approximately {seconds / 3600:.3f} hours"
    )
    if cache is not None:
        print(f"Matched all {len(selected)} raw SHA-256 digests.")


if __name__ == "__main__":
    audit(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
