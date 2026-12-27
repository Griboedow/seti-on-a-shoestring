"""Fetch northern TESS cutouts for a blind check of the ZTF secondary phases."""

import sys
from pathlib import Path

import pandas as pd
from tess_stars2px import tess_stars2px_function_entry as project

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
sys.path.insert(1, str(ROOT.parent / "repeat"))
import download


def sectors():
    d = pd.read_csv(ROOT.parent / "repeat" / "sectors.csv").drop_duplicates("tic")
    p = d[d.tic.isin([229944268, 256299188])].reset_index(drop=True)
    i, _, _, s, cam, cc, _x, _y, *_ = project(
        p.index.to_numpy(), p.ra.to_numpy(), p.dec.to_numpy(), aberrate=False
    )
    m = (s >= 40) & (s <= 55)
    q = p.loc[i[m], ["tic", "source_id", "ra", "dec"]].copy()
    q["sector"] = s[m]
    q["camera"] = cam[m]
    q["ccd"] = cc[m]
    q["test"] = True
    q.sort_values(["sector", "tic"]).to_csv(ROOT / "sectors.csv", index=False)
    print(q.groupby("tic").sector.apply(list), flush=True)


if __name__ == "__main__":
    sectors()
    if "--fetch" in sys.argv:
        download.ROOT = ROOT
        download.SCR = SCR
        download.run(True)
