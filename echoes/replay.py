"""Reproduce the fixed-product analysis from the four saved FITS manifests."""
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd


MANIFESTS = ("manifest.csv", "additional_manifest.csv", "fast_manifest.csv",
             "fast_additional_manifest.csv")
STEPS = ("extract", "analysis", "joint", "followup", "fast",
         "specificity", "persistence", "injections", "figure", "checks")


def manifests():
    rows = pd.concat([pd.read_csv(name) for name in MANIFESTS], ignore_index=True)
    if rows.duplicated(["archive_tic", "sector", "cadence"]).any():
        raise ValueError("Duplicate FITS entry")
    return rows


def verify(row):
    from get_data import fetch
    meta = fetch((row.archive_tic, row.sector, row.cadence, row.url))
    for key in ("sha256", "size", "nrows", "good", "camera", "ccd"):
        if meta[key] != getattr(row, key):
            raise ValueError(f"{key} mismatch in {row.url}")


def main():
    os.chdir(Path(__file__).resolve().parent)
    rows = manifests()
    print(f"Checking {len(rows)} TESS products ({rows['size'].sum():,} bytes)", flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i, _ in enumerate(pool.map(verify, rows.itertuples()), 1):
            if i % 20 == 0 or i == len(rows):
                print(f"Verified {i} of {len(rows)}", flush=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_NUM_THREADS="1", PYTHONUTF8="1")
    for step in STEPS:
        print(f"Running {step}.py", flush=True)
        subprocess.run([sys.executable, f"{step}.py"], check=True, env=env)


if __name__ == "__main__":
    main()
