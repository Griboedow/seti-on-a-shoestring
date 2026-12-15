"""Audit the sample, selection cuts and reduced data offline. Optionally check raw ranges."""

import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
from fetch import digest
from sampling import BASE, HERE, rows, up

sys.path.insert(0, str(HERE.parents[2]))
from pulsekeys.response.extract import choose_gates


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def audit(cache=None):
    selected, catalog, gates = (
        rows(HERE / (stem + ".csv")) for stem in ("sample", "catalog", "gates")
    )
    archives = {r["archive"]: r for r in rows(BASE / "archives.csv")}
    earlier = {
        r["name"]
        for r in rows(BASE / "sample.csv") + rows(BASE.parent / "deep/data/sample.csv")
    }
    names = [r["name"] for r in selected]
    check(len(selected) == len(catalog) == len(gates) == 665, "sample size")
    check(
        names == sorted(set(names)) and not (earlier | up.EXCLUDED).intersection(names),
        "source reuse",
    )
    check(sum(int(r["rotations"]) for r in selected) == 733052, "rotation count")
    check(sum(int(r["bundles"]) for r in selected) == 2868, "bundle count")
    check(
        sum(int(r["end"]) - int(r["start"]) for r in selected) == 5877370874,
        "range size",
    )
    check({r["archive"] for r in selected} == set(archives), "missing archive")
    eligible = [r["name"] for r in gates if r["status"] == "eligible"]
    nr = seconds = 0
    with np.load(HERE / "windows.npz", allow_pickle=False) as arrays:
        check(arrays.files == eligible, "array keys or order differ")
        for source, r, gate in zip(selected, catalog, gates, strict=True):
            name = r["name"]
            n = int(r["rotations"])
            check(all(r[k] == v for k, v in source.items()), name)
            check(
                1024 <= n <= 2047 and int(r["bundles"]) > 0 and r["reordered"] == "0",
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
            nr += n
            seconds += n * period
    print(
        f"Verified {len(selected)} targets, {len(eligible)} eligible, {nr} rotations, approximately {seconds / 3600:.3f} hours"
    )
    if cache is not None:
        print(f"Matched all {len(selected)} raw SHA-256 digests.")


if __name__ == "__main__":
    audit(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
