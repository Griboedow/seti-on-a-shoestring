"""Read the pinned public GUPPI ranges, with checks on each block and repeat download."""

import csv
import hashlib
import os
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
CACHE = Path(os.environ.get("VOLTAGE_CACHE", HERE / "scratch"))
HEAD, BLOCK, CHANNEL = 6400, 33062912, 516608
BLOCKS = (8, 40, 72, 104)
FS = 2929687.5
TLS = threading.local()


def read(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def location(uid, k):
    return CACHE / f"{uid}_{k:03d}.bin"


def header(r, k, b):
    cards = [b[i : i + 80].decode("ascii").strip() for i in range(0, HEAD, 80)]
    assert cards[-1] == "END"
    h = {c[:8].strip(): c[10:].strip().strip("'").strip() for c in cards[:-1]}
    assert h["SRC_NAME"].upper() == r["star"] + (
        "_OFF" if r["direction"] == "OFF" else ""
    )
    assert h["PKTFMT"] == "1SFA" and h["FD_POLN"] == "LIN"
    day, sec = map(int, re.search(r"_guppi_(\d{5})_(\d{5})_", r["url"]).groups())
    for key, v in {
        "OBSFREQ": 1406.25,
        "BLOCSIZE": BLOCK,
        "DIRECTIO": 0,
        "NBITS": 2,
        "NPOL": 4,
        "OBSNCHAN": 64,
        "CHAN_BW": FS / 1.0e6,
        "STT_IMJD": day,
        "STT_SMJD": sec,
        "NDROP": 0,
        "OVERLAP": 0,
        "PKTIDX": k * 16144,
    }.items():
        if float(h[key]) != v:
            raise ValueError(f"{key}={h[key]} expected {v}")
    assert abs(float(h["TBIN"]) - 1 / FS) < 1e-14
    assert abs((float(r["mjd"]) - day) * 86400 - sec) < 2.1
    return int(h["PKTIDX"])


def one(r, k, known):
    uid = r["id"]
    f = location(uid, k)
    lo = (HEAD + BLOCK) * k
    hi = lo + HEAD + 6 * CHANNEL - 1
    if not f.exists():
        if not hasattr(TLS, "session"):
            TLS.session = requests.Session()
        for trial in range(4):
            try:
                hdr = {"Range": f"bytes={lo}-{hi}", "Accept-Encoding": "identity"}
                with TLS.session.get(
                    r["url"], headers=hdr, timeout=(12, 45), stream=True
                ) as resp:
                    resp.raise_for_status()
                    if (
                        resp.status_code != 206
                        or resp.headers.get("Content-Range")
                        != f"bytes {lo}-{hi}/{r['size']}"
                    ):
                        raise OSError("Incorrect content range")
                    b = resp.content
                    if len(b) != hi - lo + 1:
                        raise OSError("Truncated block")
                part = f.with_suffix(".part")
                part.write_bytes(b)
                part.replace(f)
                break
            except OSError:
                if trial == 3:
                    raise
                time.sleep(2**trial)
    b = f.read_bytes()
    assert len(b) == hi - lo + 1
    digest = hashlib.sha256(b).hexdigest()
    packet = header(r, k, b)
    if known and known.get((uid, k)) != digest:
        raise ValueError("Block digest differs from the pinned input")
    day, sec = map(int, re.search(r"_guppi_(\d{5})_(\d{5})_", r["url"]).groups())
    return {
        "id": uid,
        "block": k,
        "first": lo,
        "last": hi,
        "packet": packet,
        "sha256": digest,
        "header_day": day,
        "header_second": sec,
        "catalog_minus_header_s": round((float(r["mjd"]) - day) * 86400 - sec, 3),
    }


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    records = read("sample.csv")
    known = (
        {(r["id"], int(r["block"])): r["sha256"] for r in read("ranges.csv")}
        if (HERE / "ranges.csv").exists()
        else {}
    )
    results = []
    failures = []
    with ThreadPoolExecutor(7) as workers:
        queue = {
            workers.submit(one, r, k, known): (r, k) for k in BLOCKS for r in records
        }
        for n, t in enumerate(as_completed(queue), 1):
            r, k = queue[t]
            try:
                results.append(t.result())
            except (OSError, ValueError, AssertionError, KeyError) as e:
                failures.append(
                    {
                        "id": r["id"],
                        "block": k,
                        "error": type(e).__name__ + ": " + str(e),
                    }
                )
                print(failures[-1], flush=True)
            if n % 20 == 0:
                print(n, len(queue), len(failures), flush=True)
    results.sort(key=lambda x: (int(x["id"]), x["block"]))
    if not known and results:
        write("ranges.csv" if not failures else "partial.csv", results)
    if failures:
        write("failures.csv", failures)
        raise SystemExit("Some blocks failed, inspect failures.csv before proceeding")
    print("Verified", len(results), "ranges", flush=True)


if __name__ == "__main__":
    main()
