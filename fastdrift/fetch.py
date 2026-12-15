"""Read one HDF5 chunk per selected integration, with strict byte limits."""

import hashlib
import shutil
import sys
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
CACHE = SCR / "ranges"
sys.path.insert(0, str(ROOT.parent / "offcheck"))
import remote_h5

WIDTH = 2**20
CAP = 425_000_000


def metadata():
    x = pd.read_csv(ROOT.parent / "offcheck" / "archive_index.csv")
    h = pd.read_csv(ROOT.parent / "ridges" / "headers.csv")
    rows = x.merge(h, on=["candidate", "scan", "source"])
    return rows[
        rows.candidate.isin(["mlc1", "mlc2"]) & rows.scan.isin([0, 2, 4])
    ].to_dict("records")


def folder(record):
    return hashlib.sha256(
        (record["url"] + " " + str(record["md5"])).encode()
    ).hexdigest()[:20]


def cached_bytes():
    return sum(p.stat().st_size for p in CACHE.glob("*/*.dat"))


def reuse(record):
    # If the source-verification step is already cached, reuse it locally.
    source = ROOT.parent / "offcheck" / "scratch" / "ranges" / folder(record)
    dest = CACHE / folder(record)
    dest.mkdir(parents=True, exist_ok=True)
    for f in source.glob("*.dat"):
        if not (dest / f.name).exists():
            shutil.copyfile(f, dest / f.name)


def panel(rec, download=False):
    idx = round((rec["mid_MHz"] - rec["fch1"]) / rec["foff"])
    center = idx // WIDTH * WIDTH + WIDTH // 2 - 1
    hz = rec["fch1"] + center * rec["foff"]
    budget = min(60_000_000, CAP - cached_bytes()) if download else 0
    fr, power, h = remote_h5.cutout(
        rec, hz, channels=WIDTH, rows=range(16), cache=CACHE, limit=budget
    )
    assert h["source_name"] == rec["source"] and abs(h["tstart"] - rec["tstart"]) < 1e-8
    assert (h["first_native_index"] + 1) % WIDTH == 0 and fr[0] < rec["mid_MHz"] < fr[
        -1
    ]
    return fr * 1e6, power, h


def main():
    report = []
    for rec in metadata():
        reuse(rec)
        f, p, h = panel(rec, download=True)
        record = {
            "candidate": rec["candidate"],
            "scan": rec["scan"],
            "source": rec["source"],
            "start_mjd": rec["tstart"],
            "first_hz": f[0],
            "last_hz": f[-1],
            "channels": len(f),
            "time_bins": len(p),
            "data_sha256": hashlib.sha256(p.tobytes()).hexdigest(),
            "archive_md5": rec["md5"],
        }
        print(
            rec["candidate"],
            rec["scan"],
            "network bytes",
            h["downloaded_bytes"],
            "cache",
            cached_bytes(),
            flush=True,
        )
        report.append(record)
        pd.DataFrame(report).to_csv(ROOT / "panels.csv", index=False)
        if h["downloaded_bytes"]:
            time.sleep(2)


if __name__ == "__main__":
    main()
