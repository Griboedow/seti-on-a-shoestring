"""Freeze all remaining 1284 MHz observations with 512 to 1,023 rotations."""

import csv
import hashlib
import importlib.util
import pathlib
import sys
from collections import defaultdict

HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE.parents[1] / "data"
CACHE = HERE.parent / "scratch" / "meer"
spec = importlib.util.spec_from_file_location("short_sampling", BASE / "sampling.py")
up = importlib.util.module_from_spec(spec)
spec.loader.exec_module(up)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def select(cache):
    cache.mkdir(parents=True, exist_ok=True)
    omit = {r["name"] for r in rows(BASE / "sample.csv")} | up.EXCLUDED
    omit.update(r["name"] for r in rows(BASE.parent / "deep/data/sample.csv"))
    omit.update(r["name"] for r in rows(BASE.parent / "reference/data/sample.csv"))
    selected = []
    for arc in rows(BASE / "archives.csv"):
        key = arc["archive"]
        blob = up.central(
            {"key": key, "links": {"self": arc["url"]}, "size": int(arc["bytes"])},
            cache,
        )
        if hashlib.sha256(blob).hexdigest() != arc["directory_sha256"]:
            raise ValueError(f"{key} directory checksum mismatch")
        e = up.entries(blob)
        groups = defaultdict(list)
        for i, (start, name) in enumerate(e):
            if "/1284/single/" not in name:
                continue
            _, psr, utc, _, _, leaf = name.split("/")
            if psr in omit:
                continue
            if leaf.endswith(".spCF") or leaf == "pipeline_info.json":
                groups[psr, utc].append((start, e[i + 1][0], leaf))
        for (psr, utc), members in groups.items():
            spans = [
                tuple(map(int, leaf[:-5].rsplit("_", 1)[1].split("-")))
                for _, _, leaf in members
                if leaf.endswith(".spCF")
            ]
            ordered = sorted(spans)
            if not ordered or not 512 <= ordered[-1][1] + 1 <= 1023:
                continue
            expected = 0
            for first, last in ordered:
                if first != expected or last < first:
                    raise ValueError(
                        f"{psr} has a missing or overlapping file sequence"
                    )
                expected = last + 1
            if len(members) != len(spans) + 1:
                raise ValueError(f"{psr} missing metadata")
            selected.append(
                {
                    "name": psr,
                    "utc": utc,
                    "archive": key,
                    "start": members[0][0],
                    "end": members[-1][1],
                    "rotations": ordered[-1][1] + 1,
                    "bundles": len(spans),
                    "reordered": int(spans != ordered),
                }
            )
    return sorted(selected, key=lambda r: r["name"])


if __name__ == "__main__":
    sample = select(pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else CACHE)
    if len({r["name"] for r in sample}) != 127 or len(sample) != 127:
        raise ValueError("Unexpected sample")
    up.write_verified(HERE / "sample.csv", sample, tuple(sample[0]))
    print(
        len(sample),
        sum(r["rotations"] for r in sample),
        sum(r["end"] - r["start"] for r in sample),
    )
