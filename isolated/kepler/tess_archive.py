"""Fetch one common strip for all overlap objects on the archived TESS FFIs."""

import io
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

import numpy as np
import pandas as pd
from sources import ROOT, SCR, save

sys.path.insert(0, str(ROOT.parents[1] / "parallax"))
import ffi

ffi.CACHE = SCR / "ffi"
ffi.CACHE.mkdir(exist_ok=True)
X0, X1, Y0, Y1 = 1640, 2028, 0, 110


def keys():
    # The earliest archived K2 aperture sample is on 8 September.
    # Include the previous TESS day for local comparison samples.
    prefix = "tess/public/ffi/s0002/2018/"
    days = [d for d in ffi._list(prefix, True) if int(d.rstrip("/").split("/")[-1]) >= 250]
    keys = [k for day in days for k in ffi._list(day + "1-3/") if k.endswith("-s_ffic.fits")]
    return sorted(keys)


def strip(m):
    return ffi.CACHE / f"pixels_{m['index']}.npy"


def get(key):
    out = {"key": key, "error": "", "sha256": ""}
    try:
        path = ffi.CACHE / (key.split("/")[-1] + ".json")
        first = None
        if not path.exists():
            time.sleep(0.36)
            stamp = key.split("/")[-1][8:17]
            # In DR42 the science header ends at block 7. A single range
            # carries that header and the common strip on this edge CCD.
            # Older duplicates only need a header request.
            if stamp.endswith("40") or stamp[:3] < "256":
                n = 7 * 2880 + 4 * ((Y1 - 1) * 2136 + X1)
                first, total, etag = ffi._range(ffi.BUCKET + key, 0, n)
                stream = io.BytesIO(first)
                for _ in range(2):
                    ffi.fits.Header.fromfile(stream)
                record = {
                    "headers": first[: stream.tell()].decode("ascii"),
                    "length": total,
                    "etag": etag,
                }
                ffi._save(path, json.dumps(record).encode())
        try:
            m = ffi._meta(key)
        except KeyError:
            # Late in the sector the bucket also lists superseded DR2 FFIs
            # with no FFIINDEX and a one-second difference in the filename.
            raw = json.loads((ffi.CACHE / (key.split("/")[-1] + ".json")).read_text())[
                "headers"
            ].encode("ascii")
            old = ffi.fits.Header.fromfile(io.BytesIO(raw))
            if old["DATA_REL"] != 2 or "FFIINDEX" in old:
                raise
            return dict(**out, release=2)
        primary = ffi.fits.Header.fromfile(io.BytesIO(m["raw"]))
        out["release"] = primary["DATA_REL"]
        assert out["release"] == 42
        h = m["h"]
        assert h["CAMERA"] == 1 and h["CCD"] == 3 and h["NAXIS1"] == 2136
        assert (
            h["SCCSA"] - 1 <= X0
            and h["SCCED"] >= X1
            and h["SCIROWS"] - 1 <= Y0
            and h["SCIROWE"] >= Y1
        )
        out.update(
            index=m["index"],
            start=m["start"],
            end=m["end"],
            quality=h["DQUALITY"],
            nframes=h["NUM_FRM"],
            etag=m["tag"].strip('"'),
        )
        if h["DQUALITY"] != 0 or h["NUM_FRM"] != 900:
            return out
        p = strip(m)
        if not p.exists():
            stride = h["NAXIS1"]
            offset = m["first"] + 4 * (Y0 * stride + X0)
            n = 4 * ((Y1 - Y0 - 1) * stride + X1 - X0)
            if first is not None and len(first) >= offset + n:
                data = first[offset : offset + n]
            else:
                data = ffi._range(m["url"], offset, n, m["tag"])[0]
            cut = np.ndarray((Y1 - Y0, X1 - X0), ">f4", buffer=data, strides=(stride * 4, 4))
            with p.with_suffix(".tmp").open("wb") as stream:
                np.save(stream, cut)
            p.with_suffix(".tmp").replace(p)
        out["sha256"] = sha256(m["raw"] + np.load(p).tobytes()).hexdigest()
    except (OSError, ValueError, KeyError, EOFError, AssertionError, RuntimeError) as exc:
        out["error"] = str(exc)[:155] or type(exc).__name__
        print(key, out["error"], flush=True)
    return out


if __name__ == "__main__":
    snapshot = "--snapshot" in sys.argv
    if snapshot:
        prior = pd.read_csv(ROOT / "tess_files.csv.gz", keep_default_na=False).set_index(
            "key", drop=False
        )
        entries = list(prior.index)

        def load(key):
            row = prior.loc[key]
            if row.error:
                return {"key": key, "error": row.error, "sha256": ""}
            new = get(key)
            assert not new["error"] and int(float(row.release)) == new["release"]
            assert row.sha256 == new["sha256"]
            return new
    else:
        entries = keys()
        load = get
    print(len(entries), entries[0], entries[-1], flush=True)
    report = []
    start = time.monotonic()
    with ThreadPoolExecutor(1) as pool:
        for i, row in enumerate(pool.map(load, entries), 1):
            report.append(row)
            if i % 50 == 0 or i in [1, 2]:
                print(
                    i,
                    row.get("index"),
                    row.get("quality"),
                    round(time.monotonic() - start, 1),
                    flush=True,
                )
            if i == 10 and all(t["error"] for t in report):
                raise RuntimeError("No valid TESS files")
    table = pd.DataFrame(report)
    if not snapshot:
        save(table, "tess_files.csv.gz")
    print(table.groupby("quality").size())
