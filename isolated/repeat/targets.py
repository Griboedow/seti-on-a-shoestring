"""Fix TESS comparison and test sectors without looking at their flux."""

from pathlib import Path

import numpy as np
import pandas as pd
from tess_stars2px import tess_stars2px_function_entry as project

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
IDS = [2258964167029150208, 2251955536316460160, 5480059965377428096, 5481831003731432704]


def sectors():
    p = pd.concat([pd.read_csv(ROOT.parent / w / "ranked.csv") for w in ["january", "sky"]])
    p = p.set_index("source_id").loc[IDS].reset_index()
    ii, _, _, s, cam, cc, _x, _y, *_ = project(
        p.index.to_numpy(), p.ra.to_numpy(), p.dec.to_numpy(), aberrate=False
    )
    rows = []
    for j, r in enumerate(p.itertuples()):
        ks = np.flatnonzero((ii == j) & (s <= 26) & (s != r.sector))
        last = np.sort(s[ks])[-3:]
        for k in ks:
            rows.append(
                {
                    "target": j,
                    "tic": [256299188, 229944268, 375033106, 150322222][j],
                    "source_id": r.source_id,
                    "ra": r.ra,
                    "dec": r.dec,
                    "sector": s[k],
                    "camera": cam[k],
                    "ccd": cc[k],
                    "discovery": r.sector,
                    "distance": abs(s[k] - r.sector),
                    "test": s[k] in last,
                }
            )
    d = pd.DataFrame(rows)
    d = d.sort_values(["test", "distance", "target", "sector"]).reset_index(drop=True)
    d["order"] = d.groupby(["test", "target"]).cumcount()
    d = d.sort_values(["test", "order", "target"])
    print(d.groupby(["tic", "test"]).sector.apply(list))
    d.to_csv(ROOT / "sectors.csv", index=False)


if __name__ == "__main__":
    sectors()
