"""Reconcile previously selected GBT scans with the public high-time archive."""
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import time

import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CACHE = HERE / "scratch"
INDEX = "https://seti.berkeley.edu/opendata/api/query-files"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def selected():
    rows = []
    for r in read(ROOT / "eight/archive.csv"):
        rows.append((r["key"], r))
    for r in read(ROOT / "offcheck/archive_index.csv"):
        if r["candidate"] in ("mlc5", "mlc8"):
            continue  # Same pointings as MLc4 and MLc3.
        rows.append((r["candidate"] + "_" + r["scan"], r))
    assert len({r["url"] for _, r in rows}) == len(rows) == 84
    return rows


def lookup(name):
    local = CACHE / (name + ".json")
    prior = ROOT / "offcheck/scratch" / (name + ".json")
    if local.exists() or prior.exists():
        return json.loads((local if local.exists() else prior).read_bytes())["data"]
    for retry in range(3):
        try:
            response = requests.get(INDEX, params={"target": name}, timeout=(12, 45))
            response.raise_for_status()
            rows = response.json()["data"]
            local.write_bytes(response.content)
            return rows
        except (requests.RequestException, ValueError, KeyError):
            if retry == 2:
                raise
            time.sleep(2**retry)


def main():
    CACHE.mkdir(exist_ok=True)
    sample = selected()
    names = sorted({r["source"] for _, r in sample})
    with ThreadPoolExecutor(3) as pool:
        db = dict(zip(names, pool.map(lookup, names)))
    rows = []
    for key, r in sample:
        prefix = r["url"].removesuffix(".0000.h5")
        matched = [x for x in db[r["source"]]
                   if x["telescope"] == "GBT" and x["target"] == r["source"]
                   and x["url"] in (prefix + ".8.0001.h5", prefix + ".0001.h5")
                   and abs(x["mjd"] - float(r["mjd"])) * 86400 < 2.1]
        if len(matched) != 1:
            raise ValueError((key, prefix, len(matched)))
        m = matched[0]
        rows.append(dict(key=key, source=r["source"], mjd=m["mjd"], url=m["url"],
                         bytes=m["size"], md5=m["md5sum"]))
    save(HERE / "archive.csv", rows)
    print(len(rows), "distinct high-time scans")


if __name__ == "__main__":
    main()
