"""Audit the long-stack manifest offline. A cache argument also checks the raw files."""

import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "data"


def rows(path):
    with path.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def require(test, reason):
    if not test:
        raise ValueError(reason)


def audit(cache=None):
    selected = rows(HERE / "sample.csv")
    catalog = rows(HERE / "catalog.csv")
    archives = {r["archive"]: r for r in rows(BASE / "archives.csv")}
    earlier = {r["name"] for r in rows(BASE / "sample.csv")} | {
        "J0835-4510",
        "J0953+0755",
    }
    require(len(selected) == len(catalog) == 80, "sample size")
    names = [r["name"] for r in selected]
    require(
        names == sorted(set(names)) and not earlier.intersection(names), "name reuse"
    )
    require(sum(int(r["rotations"]) for r in selected) == 500912, "rotation count")
    require(
        sum(int(r["end"]) - int(r["start"]) for r in selected) == 3958151818,
        "range size",
    )
    require(sum(int(r["reordered"]) for r in selected) == 10, "reordered bundle count")
    require({r["archive"] for r in selected} == set(archives), "missing archive")
    keep = nr = seconds = 0
    for target, r in zip(selected, catalog):
        key = r["name"]
        require(all(r[k] == v for k, v in target.items()), key)
        require(int(r["rotations"]) >= 2048 and int(r["bundles"]) > 0, key)
        require(
            0
            <= int(r["start"])
            < int(r["end"])
            <= int(archives[r["archive"]]["bytes"]),
            key,
        )
        require(re.fullmatch(r"[a-f0-9]{64}", r["sha256"]), key)
        if cache is not None:
            h = hashlib.sha256()
            with (cache / (key + ".segment")).open("rb") as f:
                for block in iter(lambda: f.read(1024 * 1024), b""):
                    h.update(block)
            require(h.hexdigest() == r["sha256"], f"Checksum mismatch: {key}")
        if r["status"] == "ok":
            period = float(r["period_s"])
            require(math.isfinite(period) and period > 0, key)
            for tag in ("on", "off"):
                windows = json.loads(r[tag])
                require(
                    windows
                    and all(
                        len(w) == 2 and all(math.isfinite(v) for v in w)
                        for w in windows
                    ),
                    key,
                )
            keep += 1
            nr += int(r["rotations"])
            seconds += int(r["rotations"]) * period
        else:
            require(r["status"] == "excluded" and r["reason"], key)
    print(
        f"Verified {len(selected)} new pulsars, {keep} usable stacks, {nr} rotations, approximately {seconds / 3600:.3f} hours"
    )
    if cache is not None:
        print(f"Matched all {len(selected)} raw SHA-256 digests.")


if __name__ == "__main__":
    audit(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
