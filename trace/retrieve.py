"""Single-threaded, capped range reads of selected HIP 13402 HDF5 chunks."""

import argparse
import hashlib
import sys
import time

import numpy as np
import pandas as pd
import requests

from predict import NATIVE, ON, ROOT, SCR, STEP, TOP

sys.path.insert(0, str(ROOT.parent / "offcheck"))
import remote_h5

CAP = 3_000_000_000
LEDGER = SCR / "requests.log"
CACHE = SCR / "ranges"
LOCATIONS = ROOT / "training.csv"
LOCK = ROOT / "training.sha256"
FORECAST = pd.read_csv(ROOT / "predictions.csv")
BLOCKS = sorted(int(b) for b in FORECAST.block.unique())
RECORDS = (
    pd.read_csv(ROOT.parent / "offcheck" / "archive_index.csv")
    .query("candidate=='mlc1' and scan in (0,2,4)")
    .sort_values("scan")
    .to_dict("records")
)


def digest(path):
    # Normalize line endings for checkouts on different platforms.
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def verify_freeze():
    if not LOCK.is_file() or not LOCATIONS.is_file():
        raise ValueError("Run search.py train before obtaining visit three")
    if digest(LOCATIONS) != LOCK.read_text().split()[0]:
        raise ValueError("Training locations changed after their freeze")


def reserved():
    if not LEDGER.exists():
        return 0
    return sum(int(x.split()[0]) for x in LEDGER.read_text().splitlines())


class CappedSession(requests.Session):
    def get(self, url, **kwargs):
        interval = kwargs["headers"]["Range"]
        start, end = map(int, interval.removeprefix("bytes=").split("-"))
        count = end - start + 1
        if reserved() + count > CAP:
            raise RuntimeError("Transfer limit reached")
        # Conservatively charge all requested ranges, including retries.
        with LEDGER.open("a", encoding="ascii") as f:
            f.write(f"{count} {interval}\n")
        time.sleep(0.9)
        return super().get(url, allow_redirects=False, **kwargs)


class Stream(remote_h5.Remote):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.client.close()
        self.client = CappedSession()


remote_h5.Remote = Stream


def raw(block, visit, download=False):
    if block not in BLOCKS or visit not in (1, 2, 3):
        raise ValueError("Outside the frozen archive list")
    if visit == 3:
        verify_freeze()
    rec = RECORDS[visit - 1]
    center = block * NATIVE + NATIVE // 2 - 1
    center_mhz = (TOP - center * STEP) * 1e-6
    f, p, h = remote_h5.cutout(
        rec,
        center_mhz,
        channels=NATIVE,
        rows=range(16),
        cache=CACHE,
        limit=60_000_000 if download else 0,
    )
    assert h["source_name"] == "HIP13402"
    assert abs(h["tstart"] - ON.tstart.iloc[visit - 1]) < 1e-8
    assert h["first_native_index"] == (block + 1) * NATIVE - 1
    assert h["tsamp"] == ON.tsamp.iloc[0] and abs(h["foff"] * 1e6 + STEP) < 1e-9
    assert np.isfinite(p).all()
    return f * 1e6, p, h


def obtain(phase):
    SCR.mkdir(exist_ok=True)
    visits = [1, 2] if phase == "train" else [3]
    results = []
    for block in BLOCKS:
        for visit in visits:
            f, p, h = raw(block, visit, download=True)
            row = {
                "block": block,
                "visit": visit,
                "scan": 2 * (visit - 1),
                "first_hz": f[0],
                "last_hz": f[-1],
                "channels": len(f),
                "integrations": len(p),
                "data_sha256": hashlib.sha256(
                    p.astype("<f4", copy=False).tobytes()
                ).hexdigest(),
                "archive_md5": RECORDS[visit - 1]["md5"],
            }
            results.append(row)
            pd.DataFrame(results).to_csv(ROOT / f"panels_{phase}.csv", index=False)
            print(block, visit, h["downloaded_bytes"], reserved(), flush=True)
            if h["downloaded_bytes"]:
                time.sleep(2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["train", "validate"])
    obtain(parser.parse_args().phase)
