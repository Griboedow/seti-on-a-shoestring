"""Download opaque ZIP ranges with the shared resumable, rate-limited fetcher."""

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from sampling import CACHE, HERE, rows

sys.path.insert(0, str(HERE.parents[2]))
from pulsekeys.reference.data.fetch import fetch


def main(cache, workers):
    cache.mkdir(parents=True, exist_ok=True)
    table = HERE / "catalog.csv"
    targets = rows(table if table.exists() else HERE / "sample.csv")
    failed = []
    with ThreadPoolExecutor(workers) as pool:
        jobs = {pool.submit(fetch, cache, r): r["name"] for r in targets}
        for index, job in enumerate(as_completed(jobs), 1):
            if job.exception():
                failed.append(jobs[job])
                print("Failed", jobs[job], job.exception(), flush=True)
            else:
                print("Ready", index, jobs[job], flush=True)
    if failed:
        raise RuntimeError(f"Retry missing ranges: {failed}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?", default=CACHE)
    parser.add_argument("workers", type=int, nargs="?", default=4)
    args = parser.parse_args()
    main(args.cache, args.workers)
