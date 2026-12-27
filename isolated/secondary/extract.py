"""Measure both northern systems, keeping per-pixel data near predicted secondaries."""

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
sys.path.insert(1, str(ROOT.parent / "south"))
from phot import reduce_sector


def run():
    ranks = pd.read_csv(ROOT / "sectors.csv")
    predictions = pd.read_csv(ROOT.parent / "ground" / "secondary.csv").set_index("tic")
    tic = pd.read_csv(ROOT.parent / "sky" / "tic.csv")
    frames = []
    records = []
    stamps = {}
    for r in ranks.itertuples(index=False):
        p = predictions.loc[r.tic]
        neighbor = tic[tic.target == r.source_id].sort_values("arcsec").iloc[1]
        q = SimpleNamespace(**r._asdict(), seconds=600, companion=[neighbor.ra, neighbor.dec])
        path = SCR / f"{r.tic}_{r.sector}.zip"
        if not path.exists():
            raise FileNotFoundError(path)
        v, meta, res = reduce_sector(q, True, path)
        dt = (v.bjd - (p.epoch - 2457000) + p.period / 2) % p.period - p.period / 2
        keep = abs(dt) < 3 * p.duration + 0.001
        key = f"{r.tic}_{r.sector}"
        stamps[key] = res[keep].astype("f4")
        v["tic"] = r.tic
        v["pixel"] = keep
        meta.update(tic=r.tic)
        frames.append(v)
        records.append(meta)
        print(r.tic, r.sector, len(v), keep.sum(), flush=True)
    pd.DataFrame(records).to_csv(ROOT / "files.csv", index=False)
    pd.concat(frames, ignore_index=True).to_csv(
        ROOT / "flux.csv.gz",
        index=False,
        float_format="%.14g",
        compression={"method": "gzip", "mtime": 0},
    )
    np.savez_compressed(ROOT / "pixels.npz", **stamps)


if __name__ == "__main__":
    run()
