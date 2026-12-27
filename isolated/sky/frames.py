"""Public MAST cutouts, centered at times determined entirely by Gaia."""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parents[1] / "parallax"))
import ffi

KEYS = ["flux", "err", "x", "y", "x0", "y0", "start", "end", "time", "index", "quality", "mask"]


def get(r, shift, folder):
    cache = folder / "scratch" / "ffi"
    cache.mkdir(parents=True, exist_ok=True)
    ffi.CACHE = cache
    out = cache / f"{r.source_id}_{r.transit_id}_{shift}.npz"
    if not out.exists():
        a = ffi.cutout(r.sector, r.camera, r.ccd, r.tdb + shift, r.ra_now, r.dec_now, workers=1)
        np.savez_compressed(out, **{k: a[k] for k in KEYS + ["url", "sha256"]})
    with np.load(out, allow_pickle=False) as f:
        return dict(f)


def gather(folder, offline=False):
    evidence = []
    cubes = []
    attempts = []
    for r in pd.read_csv(folder / "ranked.csv").itertuples():
        for shift in (0, -1, 1):
            key = {"source_id": r.source_id, "transit_id": r.transit_id, "shift": shift}
            out = folder / "scratch" / "ffi" / f"{r.source_id}_{r.transit_id}_{shift}.npz"
            if offline and not out.exists():
                attempts.append(dict(**key, cube=-1))
                continue
            print(time.strftime("%T", time.gmtime()), r.source_id, shift, flush=True)
            a = get(r, shift, folder)
            i = len(cubes)
            cubes.append(a)
            attempts.append(dict(**key, cube=i))
            for j in range(len(a["time"])):
                evidence.append(
                    dict(
                        **key,
                        cube=i,
                        offset=j - 6,
                        url=a["url"][j],
                        sha256=a["sha256"][j],
                        index=a["index"][j],
                        quality=a["quality"][j],
                        start=a["start"][j],
                        end=a["end"][j],
                    )
                )
    pd.DataFrame(attempts).to_csv(folder / "attempts.csv", index=False)
    if cubes:
        pd.DataFrame(evidence).to_csv(folder / "images.csv", index=False)
        np.savez_compressed(
            folder / "frames.npz", **{k: np.stack([a[k] for a in cubes]) for k in KEYS}
        )


if __name__ == "__main__":
    gather(
        HERE.parent / "gaia" if "--targeted" in sys.argv else HERE, offline="--offline" in sys.argv
    )
