"""Use the original four windows on a new set of validated pulse profiles."""

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT.parent / "response"))
from extract import choose_gates

sys.path.insert(0, str(ROOT))

LABELS = ["pulse", "baseline", "early", "late"]


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def from_archive(row):
    windows = {key: json.loads(row[key]) for key in ("on", "off")}
    return choose_gates(windows)


def limits(gates):
    return {
        f"{label}_{edge}": val
        for label, (a, b) in zip(LABELS, gates)
        for edge, val in (("start", a), ("stop", b))
    }


def collect(cache):
    from data.census import read_stack

    catalog = rows(ROOT / "data/catalog.csv")
    assert len(catalog) == len(rows(ROOT / "data/sample.csv"))
    kept = {}
    records = []
    for r in catalog:
        name = r["name"]
        rec = {
            "name": name,
            "available": int(r["rotations"]),
            "status": r["status"],
            "period_s": r["period_s"],
            "reason": r["reason"],
        }
        records.append(rec)
        if r["status"] != "ok":
            continue
        try:
            gates = from_archive(r)
        except ValueError as exc:
            rec.update(status="excluded", reason=str(exc))
            continue
        rec.update(limits(gates))
        data, meta = read_stack(name, cache)
        assert gates == choose_gates(meta["windows"])
        a = np.column_stack(
            [data[:, 0, l:h].mean(1, dtype=np.float64) for l, h in gates]
        )
        del data
        assert np.isfinite(a).all() and len(a) == int(r["rotations"])
        kept[name] = a
        if len(kept) % 10 == 0:
            print("Extracted", len(kept), flush=True)
    fields = [
        "name",
        "available",
        "status",
        "period_s",
        "reason",
        *limits([(0, 0)] * 4),
    ]
    with (HERE / "gates.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    np.savez_compressed(HERE / "windows.npz", **kept)
    print("Available gates", len(kept), sum(map(len, kept.values())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?", default=ROOT / "scratch/meer")
    collect(parser.parse_args().cache)
