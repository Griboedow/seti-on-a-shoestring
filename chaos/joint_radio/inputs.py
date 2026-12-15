"""Fixed observations, raw-byte acquisition and checksums for the radio test."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
CACHE = HERE / "scratch"
sys.path.insert(0, str(BASE))
from archive import read, save
import collect
from pairs import envelopes

NEW = (72, 144, 216, 288)
assert set(NEW).isdisjoint((*collect.WINDOWS, 36, 132, 228, 324, *range(20, 381, 24)))


def digest(path):
    b = path.read_bytes()
    if path.suffix != ".npy":
        b = b.replace(b"\r\n", b"\n")
    return hashlib.sha256(b).hexdigest()


def schedule():
    rows = []
    for folder in (".", "extension"):
        files = read(BASE / folder / "archive.csv")
        original = read(BASE / folder / "manifest.csv")
        for i, (row, old) in enumerate(zip(files, original, strict=True)):
            assert row["key"] == old["key"] and row["md5"] == old["md5"]
            star = files[i-i%6]["source"]
            assert (i%2 == 0) == (row["source"] == star)
            rows.append(dict(group=len(rows)//6, star=star, scan=i%6, folder=folder,
                             original=old["sha256"], **row))
    assert len({r["key"] for r in rows}) == len({r["md5"] for r in rows}) == len(rows) == 168
    return rows


def path(row):
    directory = BASE / row["folder"] / "scratch" if row["scan"] < 2 else CACHE
    return directory / (row["key"]+".npy")


def acquire(row):
    fresh = row["scan"] >= 2
    if not fresh and path(row).exists() and digest(path(row)) == row["original"]:
        return None
    collect.CACHE = CACHE if fresh else CACHE / "old"
    collect.WINDOWS = NEW if fresh else (64, 160, 256, 352)
    collect.CACHE.mkdir(parents=True, exist_ok=True)
    data = collect.retry(row)
    if not fresh:
        assert data["sha256"] == row["original"]
        return None
    return dict(**data, blocks=" ".join(map(str, NEW)))


def fetch():
    jobs = schedule()
    records = {}
    with ProcessPoolExecutor(6) as pool:
        future = {pool.submit(acquire, row): row["key"] for row in jobs}
        for task in as_completed(future):
            try:
                info = task.result()
                if info:
                    records[info["key"]] = info
                    print(len(records), info["key"], flush=True)
            except Exception as exc:
                print("Unavailable", future[task], str(exc)[:300], flush=True)
    all_rows = [records[r["key"]] for r in jobs if r["key"] in records]
    dest = HERE / "manifest.csv"
    if dest.exists():
        assert [x["sha256"] for x in all_rows] == [x["sha256"] for x in read(dest)]
    elif len(all_rows) == 112:
        save(dest, all_rows)
    else:
        raise RuntimeError("Incomplete acquisition. Retry before using this sample.")


def power(row, validation=None):
    if row["scan"] >= 2:
        if validation is None:
            raise ValueError("Use the locked validation stage")
        expected = validation[row["key"]]
    else:
        expected = row["original"]
    src = path(row)
    if row["scan"] < 2 and (not src.exists() or digest(src) != expected):
        src = CACHE / "old" / (row["key"]+".npy")
    if digest(src) != expected:
        raise ValueError("Source digest mismatch")
    y = envelopes(np.load(src, allow_pickle=False))["quantized"][0]
    return np.ascontiguousarray(y.transpose(1, 0, 2))


if __name__ == "__main__":
    fetch()
