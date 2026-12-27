"""Store the union of exactly the image samples needed by both comparisons."""

import sys
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sky"))
from cutouts import product
from positions import ROOT

SHIFTS = range(-10, 11, 2)


def unpack(r, session):
    raw = product(r, ROOT, session, False)
    t = raw["t"]
    good = np.flatnonzero(np.isfinite(t))
    keep = np.zeros(len(t), bool)
    for shift in SHIFTS:
        lag = abs(t - r.tdb - shift) * 24
        keep |= (lag <= 20) & ((lag >= 10) | (lag <= 1) | (shift == 0))
        closest = np.argmin(lag[good])
        keep[good[max(0, closest - 6) : closest + 7]] = True
    a = {k: raw[k][keep] for k in ("flux", "err", "t", "quality")}
    a.update(x=raw["x"], y=raw["y"], index=np.flatnonzero(keep))
    file = ROOT / f"s{r.sector}_{r.source_id}.npz"
    np.savez_compressed(file, **a)
    source = ROOT / "scratch" / file.with_suffix(".zip").name
    return {
        "source_id": r.source_id,
        "sector": r.sector,
        "url": raw["url"],
        "n": len(t),
        "saved": keep.sum(),
        "zip_sha256": sha256(source.read_bytes()).hexdigest(),
        "stored": sha256(file.read_bytes()).hexdigest(),
    }


def run():
    records = []
    with requests.Session() as session:
        for r in pd.read_csv(ROOT / "ranked.csv").itertuples():
            cached = (ROOT / "scratch" / f"s{r.sector}_{r.source_id}.zip").is_file()
            if "--offline" in sys.argv and not cached:
                raise FileNotFoundError(r.source_id)
            records.append(unpack(r, session))
            if not cached:
                time.sleep(2)
    pd.DataFrame(records).to_csv(ROOT / "files.csv", index=False)


if __name__ == "__main__":
    run()
