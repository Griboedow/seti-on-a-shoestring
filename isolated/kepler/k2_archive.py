"""Rebuild K2 aperture, pipeline and centroid arrays for both samples."""

import gzip
import io
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

import numpy as np
import pandas as pd
from astropy.io import fits
from sources import K2BASE, ROOT, SCR, cached, fetch, save

KEPLER = SCR / "kepler"
NAMES = ["TIME", "CADENCENO", "SAP_QUALITY", "SAP_FLUX", "PDCSAP_FLUX", "MOM_CENTR1", "MOM_CENTR2"]
SHORT = ["time", "cad", "quality", "sap", "pdc", "x", "y"]


def inputs():
    sky = pd.read_csv(ROOT / "overlap.csv")
    pal = pd.read_csv(ROOT / "stars.csv.gz")
    d = pd.concat([sky[["epic", "campaign"]], pal[["epic", "campaign"]]]).drop_duplicates()
    index = cached("s3k2m", K2BASE + "manifest.txt.gz")
    with gzip.open(index, "rt") as stream:
        files = {
            int(m.group(1)): line.strip()
            for line in stream
            if (line.startswith(("lightcurves/c17/", "lightcurves/c19/")))
            and (m := re.search(r"ktwo([0-9]+)-c[0-9]+_llc.fits", line))
        }
    return [(int(t.epic), int(t.campaign), files.get(t.epic)) for t in d.itertuples()]


def read(epic):
    with np.load(KEPLER / f"{epic}.npz") as data:
        return {name: data[name] for name in SHORT}


def acquire(item):
    epic, camp, key = item
    path = KEPLER / f"{epic}.npz"
    if path.exists():
        with np.load(path) as cache:
            return json.loads(cache["header"].item())
    meta = {"epic": epic, "campaign": camp, "key": key, "sha256": "", "rows": 0, "error": ""}
    if key is None:
        return {**meta, "error": "No S3 manifest entry"}
    try:
        time.sleep(0.28)
        raw = fetch(K2BASE + key)
        with fits.open(io.BytesIO(raw), memmap=False) as hd:
            ph, h, d = hd[0].header, hd[1].header, hd[1].data
            assert (
                ph["KEPLERID"] == epic
                and ph["CAMPAIGN"] == camp
                and ph["OBSMODE"].strip() == "long cadence"
            )
            assert h["TIMESYS"] == "TDB" and h["BJDREFI"] == 2454833 and h["BJDREFF"] == 0
            assert np.all(np.diff(d["CADENCENO"]) > 0)
            meta.update(
                sha256=sha256(raw).hexdigest(),
                rows=len(d),
                release=ph["DATA_REL"],
                channel=ph["CHANNEL"],
                step=h["TIMEDEL"],
                finite_sap=int(np.isfinite(d["SAP_FLUX"]).sum()),
                finite_pdc=int(np.isfinite(d["PDCSAP_FLUX"]).sum()),
                bytes=len(raw),
            )
            vals = {
                short: d[name].astype(d[name].dtype.newbyteorder("="))
                for short, name in zip(SHORT, NAMES)
            }
            with path.with_suffix(".tmp").open("wb") as stream:
                np.savez_compressed(stream, header=json.dumps(meta), **vals)
            path.with_suffix(".tmp").replace(path)
    except (OSError, ValueError, KeyError, EOFError, AssertionError, RuntimeError) as exc:
        meta["error"] = str(exc)[:180] or type(exc).__name__
        print(epic, meta["error"], flush=True)
    return meta


def main():
    KEPLER.mkdir(exist_ok=True)
    work = inputs()
    print(len(work), sum(i[2] is None for i in work), "not listed", flush=True)
    snapshot = "--snapshot" in sys.argv
    if snapshot:
        prior = pd.read_csv(ROOT / "k2_files.csv.gz", keep_default_na=False).set_index(
            "epic", drop=False
        )

        def load(item):
            e, _, key = item
            expected = prior.loc[e]
            assert expected.key == key
            if expected.error:
                return {
                    "epic": e,
                    "campaign": expected.campaign,
                    "key": key,
                    "rows": 0,
                    "error": expected.error,
                }
            row = acquire(item)
            assert row["sha256"] == expected.sha256
            return row
    else:
        load = acquire
    start = time.monotonic()
    report = []
    with ThreadPoolExecutor(1) as pool:
        for i, row in enumerate(pool.map(load, work), 1):
            report.append(row)
            if i % 100 == 0 or i in [1, 2, 171]:
                print(i, row["epic"], row["rows"], round(time.monotonic() - start, 1), flush=True)
            if i == 171 and not snapshot:
                save(pd.DataFrame(report), "overlap_files.csv")
            if i == 10 and all(t["error"] for t in report):
                raise RuntimeError("No valid K2 files")
    files = pd.DataFrame(report)
    if not snapshot:
        save(files, "k2_files.csv.gz")
    print(files.groupby("campaign")[["rows", "finite_sap", "finite_pdc"]].sum())


if __name__ == "__main__":
    main()
