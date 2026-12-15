"""Fetch four fixed time/frequency blocks per scan, with no power statistics."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import sys
import time

import numpy as np

from archive import HERE, ROOT, CACHE, read, save
sys.path.insert(0, str(ROOT / "offcheck"))
from remote_h5 import Remote, h5py

WINDOWS = (64, 160, 256, 352)
DT = 1024 / 2_929_687.5
F0, DF = 1926.26953125, -0.3662109375


def fetch(row):
    key = row["key"]
    path = CACHE / (key + ".npy")
    meta = path.with_suffix(".json")
    if path.exists() and meta.exists():
        record = json.loads(meta.read_bytes())
        if (record["md5"] == row["md5"] and
                hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]):
            return record
    with Remote(row, cache=CACHE / "ranges", limit=24_000_000) as stream:
        with h5py.File(stream, "r") as f:
            if not isinstance(f.get("data", getlink=True), h5py.HardLink):
                raise ValueError("Missing internal array")
            d = f["data"]
            a = d.attrs
            src = a["source_name"]
            if isinstance(src, bytes):
                src = src.decode("ascii")
            if not (src.upper() == row["source"] and
                    abs(a["tstart"] - float(row["mjd"])) * 86400 < 2.1 and
                    abs(a["tsamp"] - DT) < 1e-11 and
                    abs(a["fch1"] - F0) < 1e-7 and abs(a["foff"] - DF) < 1e-10 and
                    d.shape[1:] == (1, 2464) and d.shape[0] >= 353 * 2048 and
                    d.chunks == (2048, 1, 512) and d.dtype in ("uint8", "float32") and
                    a["nbits"] == 8):
                raise ValueError((key, src, d.shape, d.dtype, d.chunks, dict(a)))
            cut = np.stack([d[i*2048:(i+1)*2048, 0, 1024:1536] for i in WINDOWS])
            record = dict(key=key, md5=row["md5"], start=float(a["tstart"]),
                          dt=float(a["tsamp"]), fch1=float(a["fch1"]), df=float(a["foff"]),
                          rows=d.shape[0], dtype=str(d.dtype))
    np.save(path, cut, allow_pickle=False)
    record["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    meta.write_text(json.dumps(record))
    return record


def retry(row):
    for n in range(3):
        try:
            return fetch(row)
        except (OSError, RuntimeError):
            if n == 2:
                raise
            time.sleep(2**n)


def main():
    CACHE.mkdir(exist_ok=True)
    rows = read(HERE / "archive.csv")
    ordered = sorted(rows, key=lambda x: int(x["key"][-1]) >= 2)
    out = {}
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs = {pool.submit(retry, r): r["key"] for r in ordered}
        for job in as_completed(jobs):
            key = jobs[job]
            try:
                out[key] = job.result()
                print(len(out), key, flush=True)
            except Exception as e:
                print(key, str(e)[:600], file=sys.stderr, flush=True)
    if len(out) != len(rows):
        raise RuntimeError(f"Missing {len(rows)-len(out)} scans. Retry before analysis.")
    records = [out[r["key"]] for r in rows]
    target = HERE / "manifest.csv"
    if target.exists() and any(
        entry["sha256"] != r["sha256"] or entry["key"] != r["key"]
        for entry, r in zip(read(target), records, strict=True)
    ):
        raise ValueError("Frozen scan digests changed")
    save(target, records)


if __name__ == "__main__":
    main()
