"""Rebuild all 21 NEOWISE visits from the checksummed local W2 image cache."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import gzip
import os
import sys

sys.dont_write_bytecode = True
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
REMNANT = HERE.parent/"remnant"
VISIT = HERE.parent/"visit"
sys.path.insert(0, str(VISIT))
from pixels import extract, correction, stamps, RADII, TARGET, BAD, VETO


def inputs():
    frames = pd.read_csv(REMNANT/"frames.csv")
    scans = pd.read_csv(REMNANT/"scans.csv").set_index("scan_id")
    manifest = pd.read_csv(REMNANT/"images.csv.gz").set_index("name")
    assert scans.index.is_unique and manifest.index.is_unique
    assert len(frames) == 310 and len(scans) == 289 and len(manifest) == 620
    assert not frames.duplicated(["scan_id", "frame_num"]).any()
    assert set(frames.scan_id) == set(scans.index)
    count = frames.groupby("scan_id").size().loc[scans.index]
    np.testing.assert_array_equal(count, scans.frames)
    np.testing.assert_allclose(frames.groupby("scan_id").mjd.mean().loc[scans.index], scans.mjd,
                               rtol=0, atol=1e-8)
    # Preserve the global row number in frames.csv as the index of every subset.
    groups = frames.groupby(frames.scan_id.map(scans.visit))
    assert len(groups) == 21
    field = pd.read_csv(PROJECT/"wings/stars.csv")
    field = field[field.cal2 | field.test2 | (field.designation == TARGET)].copy()
    field["role"] = np.select([field.cal2, field.test2], ["cal", "test"], default="target")
    jobs = []
    for visit, subset in groups:
        paths = {}
        for f in subset.itertuples():
            names = [f"{f.scan_id}{f.frame_num:03d}-w2-{suffix}"
                     for suffix in ("int-1b.fits", "msk-1b.fits.gz")]
            paths[f.Index] = [(n, int(manifest.loc[n, "size"]), manifest.loc[n, "sha256"])
                              for n in names]
        jobs.append((int(visit), subset, paths, field))
    return jobs


def checked_path(item):
    name, size, digest = item
    for cache in [VISIT/"scratch", REMNANT/"scratch"]:
        path = cache/name
        if path.is_file() and path.stat().st_size == size:
            if sha256(path.read_bytes()).hexdigest() == digest:
                return path
    raise ValueError(f"No matching local bytes for {name}. Run resolve/remnant/images.py first.")


def process(job):
    visit, frames, paths, field = job
    files = {i: [checked_path(item) for item in pair] for i, pair in paths.items()}

    def reader(f):
        image, mask = files[f.Index]
        data, h = fits.getdata(image, header=True, memmap=False)
        bits = fits.getdata(mask, memmap=False).astype("int64") & VETO
        assert h["SCAN"] == f.scan_id and h["BAND"] == 2 and h["FRNUM"] == f.frame_num
        assert abs(h["MJD_OBS"] - f.mjd) < 1e-8 and data.shape == bits.shape
        # Same NEOWISE mask translation as resolve/visit/pixels.py.
        flags = (bits & BAD) | ((bits != 0).astype("int64") << 1)
        return data, flags, WCS(h)

    table = pd.concat([extract(f, field, reader) for f in frames.itertuples()],
                      ignore_index=True)
    table["run"] = visit
    stack = stamps(table, frames, reader)
    summary = []
    for radius in RADII:
        checks = []
        values = correction(table, stack, radius, visit, checks)
        for key, array in zip(["corrected", "unit", "loss"], values):
            table[f"{key}{radius}"] = array
        errors = np.array([r["error"] for r in checks])
        summary.append(dict(visit=visit, radius=radius, n=len(errors),
            abs_q90=np.quantile(abs(errors), .90) if len(errors) else np.nan,
            median=np.median(errors) if len(errors) else np.nan))
    print("Processed visit", visit, "frames", len(frames), flush=True)
    return table, summary


def main(workers):
    jobs = inputs()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(process, jobs))
    table = pd.concat([data for data, _ in results], ignore_index=True)
    summary = pd.DataFrame([item for _, rows in results for item in rows])
    assert not table.duplicated(["index","designation"]).any()
    assert set(table["index"]) == set(range(310)) and len(summary) == 63
    # Compare against the 2015 replay without changing the new global indices.
    old = pd.read_csv(VISIT/"photometry.csv.gz")
    check = table[table.run == 5].copy().reset_index(drop=True)
    check["index"] = pd.factorize(check["index"], sort=True)[0]
    check["run"] = "neo"
    pd.testing.assert_frame_equal(check, old, rtol=1e-9, atol=1e-8, check_dtype=False)
    text = table.to_csv(index=False, float_format="%.13g").encode()
    (HERE/"photometry.csv.gz").write_bytes(gzip.compress(text, mtime=0))
    summary.to_csv(HERE/"checks.csv", index=False, float_format="%.13g")
    print("Verified 620 inputs and reproduced the 13-frame visit.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    main(parser.parse_args().workers)
