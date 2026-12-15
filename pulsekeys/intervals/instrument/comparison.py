"""Verify the original target and fetch the independent neighboring-pulsar profile."""

import hashlib
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "data"))
sys.path.insert(0, str(HERE.parents[2]))

from sampling import BASE, CACHE, rows, up

from pulsekeys.reference.data.fetch import digest, fetch
from pulsekeys.reference.data.reduce import decode

NEIGHBOR = "J1644-4559"
TARGET = "J1643-4505"
OTHER = HERE.parent / "scratch" / "instrument"


def observation():
    key = "06_J1622-4347_J1707-4417.zip"
    arc = next(r for r in rows(BASE / "archives.csv") if r["archive"] == key)
    CACHE.mkdir(parents=True, exist_ok=True)
    directory = up.central(
        {"key": key, "links": {"self": arc["url"]}, "size": int(arc["bytes"])}, CACHE
    )
    if hashlib.sha256(directory).hexdigest() != arc["directory_sha256"]:
        raise ValueError("Unexpected archive directory")
    entries = up.entries(directory)
    utc = "2019-11-01-08:58:44"
    selected = [
        (s, entries[i + 1][0], path)
        for i, (s, path) in enumerate(entries)
        if f"/{NEIGHBOR}/{utc}/1284/single/" in path
        and path.endswith((".spCF", "/pipeline_info.json"))
    ]
    spans = [
        tuple(map(int, path[:-5].rsplit("_", 1)[1].split("-")))
        for _, _, path in selected
        if path.endswith(".spCF")
    ]
    if spans != [(0, 255), (256, 459)] or len(selected) != 3:
        raise ValueError("Unexpected comparison observation")
    return {
        "name": NEIGHBOR,
        "utc": utc,
        "archive": key,
        "start": selected[0][0],
        "end": selected[-1][1],
        "rotations": 460,
        "bundles": len(spans),
        "reordered": 0,
    }


def main():
    OTHER.mkdir(parents=True, exist_ok=True)
    row = observation()
    target = next(
        r for r in rows(HERE.parent / "data" / "catalog.csv") if r["name"] == TARGET
    )
    fetch(CACHE, target)
    table = HERE / "comparison.csv"
    if table.exists():
        row["sha256"] = rows(table)[0]["sha256"]
    fetch(OTHER, row)
    path = OTHER / (NEIGHBOR + ".segment")
    row["sha256"] = digest(path)
    _, _, period = decode(row, path.read_bytes())
    row["period_s"] = period
    up.write_verified(table, [row], tuple(row))
    print(row)


if __name__ == "__main__":
    main()
