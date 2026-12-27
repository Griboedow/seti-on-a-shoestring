"""Sky position and sector split for the one unresolved clock."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from tess_stars2px import tess_stars2px_function_entry as project

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
sys.path.insert(1, str(ROOT.parent / "repeat"))
import download


def sectors():
    p = pd.read_csv(ROOT.parent / "sky" / "ranked.csv")
    p = p[p.source_id == 5480059965377428096]
    _i, _, _, s, cam, cc, _x, _y, *_ = project(
        p.index.to_numpy(), p.ra.to_numpy(), p.dec.to_numpy(), aberrate=False
    )
    r = next(p.itertuples())
    d = pd.DataFrame(
        {
            "tic": 375033106,
            "source_id": r.source_id,
            "ra": r.ra,
            "dec": r.dec,
            "sector": s,
            "camera": cam,
            "ccd": cc,
            "test": s >= 61,
            "seconds": np.select([s <= 26, s <= 55], [1800, 600], default=200),
        }
    )
    d = d[d.sector <= 69]
    assert set(d[d.test].sector) == {61, 62, 63, 64, 65, 66, 67, 69}
    d.to_csv(ROOT / "all.csv", index=False)
    d[d.sector > 26].to_csv(ROOT / "sectors.csv", index=False)


if __name__ == "__main__":
    sectors()
    if "--fetch" in sys.argv:
        download.ROOT = ROOT
        download.SCR = SCR
        download.run(True)
