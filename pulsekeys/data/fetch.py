"""Download selected byte ranges. Existing .segment files are checked by census.py."""

import csv
import hashlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from sampling import API, HERE, get


def fetch(cache, row):
    psr = row["name"]
    dest = cache / (psr + ".segment")
    start, end = int(row["start"]), int(row["end"])
    expected = row.get("sha256")
    if dest.exists():
        a = dest.read_bytes()
        if len(a) == end - start and (
            not expected or hashlib.sha256(a).hexdigest() == expected
        ):
            return
        raise RuntimeError(f"Bad cache for {psr}. Quarantine the file before retrying.")
    url = API + "/files/" + row["archive"] + "/content"
    a = get(url, start, end)
    if not a.startswith(b"PK\x03\x04") or (
        expected and hashlib.sha256(a).hexdigest() != expected
    ):
        raise ValueError(f"Unexpected content for {psr}")
    tmp = dest.with_suffix(".partial")
    tmp.write_bytes(a)
    tmp.replace(dest)


def main(cache, workers=4):
    cache.mkdir(parents=True, exist_ok=True)
    table = HERE / "catalog.csv"
    if not table.exists():
        table = HERE / "sample.csv"
    with table.open() as f:
        rows = list(csv.DictReader(f))
    bad = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(fetch, cache, r): r["name"] for r in rows}
        for i, j in enumerate(as_completed(jobs), 1):
            try:
                j.result()
            except (OSError, ValueError, RuntimeError) as exc:
                print("FAILED", jobs[j], str(exc), flush=True)
                bad.append(jobs[j])
            print(i, jobs[j], time.strftime("%H:%M:%S"), flush=True)
    if bad:
        raise RuntimeError("Unavailable segments: " + ", ".join(bad))


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 4)
