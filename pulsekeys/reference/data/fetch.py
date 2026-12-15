"""Resume the fixed range downloads in bounded chunks, without decoding pulses."""

import hashlib
import pathlib
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from email.utils import parsedate_to_datetime
from http.client import IncompleteRead
from threading import Lock
from urllib.error import HTTPError

from sampling import CACHE, HERE, rows, up

CHUNK = 24 * 1024 * 1024
INTERVAL = 0.6  # At most 100 request starts per minute for the entire pool.
throttle = Lock()
resume_at = 0.0


def fetch_chunk(url, start, end):
    """Honor rate limits across workers."""
    global resume_at
    for attempt in range(6):
        while True:
            with throttle:
                now = time.monotonic()
                wait = resume_at - now
                if wait <= 0:
                    resume_at = now + INTERVAL
                    break
            time.sleep(wait)
        try:
            return up._get(url, start, end)
        except HTTPError as exc:
            if exc.code != 429 or attempt == 5:
                raise
            delay = exc.headers.get("Retry-After", "")
            try:
                seconds = (
                    int(delay)
                    if delay.isdigit()
                    else parsedate_to_datetime(delay).timestamp() - time.time()
                )
            except (TypeError, ValueError, OverflowError):
                seconds = 0
            wait = max(60, seconds)
            with throttle:
                resume_at = max(resume_at, time.monotonic() + wait)
            print("Rate limit, waiting", wait, "seconds", flush=True)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def fetch(cache, row):
    start, end = int(row["start"]), int(row["end"])
    name = row["name"]
    dest = cache / (name + ".segment")
    part = cache / (name + ".part")
    if dest.exists():
        if dest.stat().st_size != end - start or (
            row.get("sha256") and digest(dest) != row["sha256"]
        ):
            raise ValueError(f"{name} existing range failed validation")
        return
    url = up.API + "/files/" + row["archive"] + "/content"
    current = part.stat().st_size if part.exists() else 0
    if current > end - start:
        raise ValueError(f"{name} bad partial length")
    with part.open("ab") as f:
        while start + current < end:
            stop = min(end, start + current + CHUNK)
            for trial in range(3):
                try:
                    data = fetch_chunk(url, start + current, stop)
                    break
                except (OSError, ValueError, IncompleteRead) as exc:
                    print("Backoff", name, exc, flush=True)
                    if trial == 2:
                        raise
                    time.sleep(10 + trial * 10)
            f.write(data)
            f.flush()
            current += len(data)
            print(
                "Received",
                name,
                current,
                end - start,
                time.strftime("%H:%M:%S"),
                flush=True,
            )
    if row.get("sha256") and digest(part) != row["sha256"]:
        raise ValueError(f"{name} SHA-256 mismatch")
    part.replace(dest)


def main(cache, workers=4):
    cache.mkdir(parents=True, exist_ok=True)
    table = HERE / "catalog.csv"
    sample = rows(table if table.exists() else HERE / "sample.csv")
    sample.sort(key=lambda r: int(r["end"]) - int(r["start"]))
    jobs = []
    while sample:
        jobs.append(sample.pop())
        if sample:
            jobs.append(sample.pop(0))
    failed = []
    with ThreadPoolExecutor(workers) as pool:
        futures = {pool.submit(fetch, cache, r): r["name"] for r in jobs}
        for i, j in enumerate(as_completed(futures), 1):
            try:
                j.result()
            except (OSError, ValueError, IncompleteRead) as exc:
                print("Failed", futures[j], exc, flush=True)
                failed.append(futures[j])
            else:
                print("Ready", i, futures[j], flush=True)
    if failed:
        raise RuntimeError(f"Retry missing ranges: {failed}")


if __name__ == "__main__":
    main(
        pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else CACHE,
        int(sys.argv[2]) if len(sys.argv) > 2 else 4,
    )
