"""Fit on known windows, lock the clocks, then acquire and test withheld times."""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

from clock_bank import H, N, TILES, pooled, choose, judge, scores

HERE = Path(__file__).resolve().parent
PILOT = HERE.parent
CACHE = HERE / "scratch"
sys.path.insert(0, str(PILOT))
from archive import read, save
import collect
from pairs import envelopes

OLD = (64, 160, 256, 352)
NEW = (36, 132, 228, 324)
assert not set(NEW).intersection((*OLD, *range(20, 381, 24)))


def digest(path):
    b = path.read_bytes()
    if path.suffix not in (".npy", ".npz"):
        b = b.replace(b"\r\n", b"\n")
    return hashlib.sha256(b).hexdigest()


def schedule():
    rows = []
    for subdir in (".", "extension"):
        base = PILOT / subdir
        eligible = {r["star"] for r in read(base / "validation.csv")
                    if r["mode"] == "quantized" and int(r["eligible"]) >= 120
                    and r["outcome"] in ("failed", "pass")}
        archive = read(base / "archive.csv")
        previous = {r["key"]: r for r in read(base / "manifest.csv")}
        for i in range(0, len(archive), 6):
            seq = archive[i:i+6]
            star = seq[0]["source"]
            if star not in eligible:
                continue
            for j, r in enumerate(seq):
                old = previous[r["key"]]
                if old["md5"] != r["md5"] or (r["source"] == star) != (j % 2 == 0):
                    raise ValueError(f"Bad scan association {star}/{j}")
                rows.append(dict(star=star, scan=j, subdir=subdir,
                                 original_sha256=old["sha256"], **r))
    if len(rows) != len({r["url"] for r in rows}) or len(rows) != 48:
        raise ValueError("Expected 48 unique GBT scans")
    if len({r["star"] for r in rows}) != 8:
        raise ValueError("Expected eight independent targets")
    return rows


def groups():
    rows = schedule()
    for i in range(0, len(rows), 6):
        yield rows[i]["star"], rows[i:i+6]


def lock_data():
    names = ("protocol.md", "search.py", "clock_bank.py", "schedule.csv", "forecast.csv",
             "old_coverage.csv", "../pairs.py", "../collect.py", "../archive.py",
             "../../offcheck/remote_h5.py")
    return {name: digest(HERE / name) for name in names}


def verify_lock():
    if json.loads((HERE / "lock.json").read_text()) != lock_data():
        raise ValueError("Selection lock changed")
    if [{k: str(v) for k, v in r.items()} for r in schedule()] != read(HERE / "schedule.csv"):
        raise ValueError("Source associations changed")


def acquire(item):
    r, fresh = item
    src = PILOT / r["subdir"] / "scratch" / (r["key"] + ".npy")
    if not fresh and src.exists() and digest(src) == r["original_sha256"]:
        return dict(key=r["key"], sha256=r["original_sha256"])
    collect.CACHE = CACHE / ("new" if fresh else "old")
    collect.WINDOWS = NEW if fresh else OLD
    meta = collect.retry(r)
    if not fresh and meta["sha256"] != r["original_sha256"]:
        raise ValueError("Discovery digest mismatch")
    return dict(**meta, blocks=" ".join(map(str, collect.WINDOWS)))


def fetch(fresh):
    if fresh:
        verify_lock()
    folder = CACHE / ("new" if fresh else "old")
    folder.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(4) as pool:
        tasks = ((r, fresh) for r in schedule())
        records = []
        for rec in pool.map(acquire, tasks):
            records.append(rec)
            print(len(records), rec["key"], flush=True)
    if fresh:
        path = HERE / "new_manifest.csv"
        if path.exists() and [r["sha256"] for r in records] != [r["sha256"] for r in read(path)]:
            raise ValueError("New samples differ from archived hashes")
        save(path, records)


def tile_series(power):
    """Interleave the two offsets and discard the tile wrapping at the edge."""
    x = np.empty((TILES, 4, 2048), dtype=np.float32)
    for i in (0, 1):
        data = np.roll(power, -8, axis=-1) if i else power
        values = envelopes(data)["quantized"][0]
        x[i::2] = values[:, :32-i].swapaxes(0, 1)
    return x


def reduced_path(split, key):
    return CACHE / f"{split}_{key}.npz"


def reduce_scan(task):
    r, fresh, sha = task
    split = "new" if fresh else "old"
    key = r["key"]
    path = CACHE / split / (key + ".npy")
    if not fresh and not path.exists():
        path = PILOT / r["subdir"] / "scratch" / (key + ".npy")
    if digest(path) != sha:
        raise ValueError("Wrong sample block " + key)
    x = tile_series(np.load(path, allow_pickle=False))
    mat = scores(x)
    np.savez(reduced_path(split, key), x=x, mat=mat)
    return dict(key=key, usable_windows=int(np.isfinite(x[:, :, 0]).sum()),
                usable_tiles=int(np.isfinite(mat).all(axis=1).sum()))


def reduce_all(fresh):
    if fresh:
        verify_lock()
        hashes = {r["key"]: r["sha256"] for r in read(HERE / "new_manifest.csv")}
    tasks = [(r, fresh, hashes[r["key"]] if fresh else r["original_sha256"]) for r in schedule()]
    with ProcessPoolExecutor(3) as pool:
        coverage = list(pool.map(reduce_scan, tasks))
    save(HERE / ("new_coverage.csv" if fresh else "old_coverage.csv"), coverage)


def load(seq, split, field="mat"):
    return np.stack([np.load(reduced_path(split, r["key"]), allow_pickle=False)[field]
                     for r in seq])


def discover():
    save(HERE / "schedule.csv", schedule())
    fetch(False)
    reduce_all(False)
    rows = []
    for star, seq in groups():
        data = load(seq, "old")
        for swap in range(8):
            pool = pooled(data, swap)
            cell = choose(pool)
            if cell is None:
                raise ValueError("No discovery coverage for " + star)
            i, j = cell
            freq = collect.F0 + collect.DF * (1024 + 8*i + 7.5)
            rows.append(dict(star=star, swap=swap, tiles=int(pool[0].sum()), tile=i, clock=j,
                             center_mhz=freq, h_samples=H[j], half_ms=1000 * H[j] * collect.DT,
                             t=float(pool[1][cell]), d=float(pool[3][cell])))
    path = HERE / "forecast.csv"
    if path.exists():
        previous = read(path)
        if any((str(x["tile"]), str(x["clock"])) != (y["tile"], y["clock"])
               for x, y in zip(rows, previous, strict=True)):
            raise ValueError("Changed discovery winner")
    else:
        save(path, rows)
    lock = HERE / "lock.json"
    if not lock.exists():
        lock.write_text(json.dumps(lock_data(), indent=2) + "\n")
    verify_lock()
    print(len(H), "clocks,", len(rows), "forecasts including swaps")


def assignment_test(rows):
    def value(r):
        return float(r["quality"]) if r["quality"] != "" else -math.inf
    observed = max(value(r) for r in rows if int(r["swap"]) == 0)
    counts = {}
    for star in sorted({r["star"] for r in rows}):
        assigned = [r for r in rows if r["star"] == star]
        assert sorted(int(r["swap"]) for r in assigned) == list(range(8))
        counts[star] = sum(value(r) < observed for r in assigned)
    total = 8 ** len(counts)
    exceed = total - math.prod(counts.values())
    return dict(observed=observed if math.isfinite(observed) else None,
                below_by_star=counts, assignments=total, as_large=exceed, fraction=exceed / total)


def validate():
    verify_lock()
    reduce_all(True)
    choices = read(HERE / "forecast.csv")
    rows, detail = [], []
    for star, seq in groups():
        data = load(seq, "new")
        for r in (r for r in choices if r["star"] == star):
            swap, i, j = (int(r[k]) for k in ("swap", "tile", "clock"))
            pool = pooled(data, swap)
            outcome = judge(pool, (i, j), int(r["tiles"]))
            rows.append(dict(star=star, swap=swap, tile=i, clock=j, **outcome))
            if not swap:
                for scan, rec in enumerate(seq):
                    detail.append(dict(star=star, scan=scan, source=rec["source"],
                                       score=data[scan, i, j],
                                       lower_tile=data[scan, i+1, j] if i < 62 else "",
                                       higher_tile=data[scan, i-1, j] if i else ""))
                print(star, outcome, flush=True)
    save(HERE / "validation.csv", rows)
    save(HERE / "directions.csv", detail)
    result = assignment_test(rows)
    (HERE / "swaps.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    if sys.argv[1:] == ["discover"]:
        discover()
    elif sys.argv[1:] == ["fetch"]:
        fetch(True)
    elif sys.argv[1:] == ["validate"]:
        validate()
    else:
        raise SystemExit("Run discover, fetch, then validate.")
