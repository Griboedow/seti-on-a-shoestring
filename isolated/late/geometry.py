"""Recreate the geometric preselection with tess-point 0.9.5.post1."""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
from fetch import DEC, RA, ROOT
from reduce import EPOCH, PERIOD, clock
from tess_stars2px import tess_stars2px_function_entry as project


def run():
    data = pd.read_csv(ROOT / "schedule.csv")
    direction = SkyCoord(RA, DEC, unit="deg")
    for mode in ("Start", "End"):
        timestamps = Time(data[mode + " Time"].tolist(), format="iso", scale="utc").tdb
        data[mode] = clock(timestamps.jd1 - 2457000 + timestamps.jd2, direction)
    _, _, _, sectors, cameras, ccds, x, y, *_ = project(
        np.array([1]), np.array([RA]), np.array([DEC]), aberrate=False
    )
    rows = []
    for sector, g in data.groupby("Sector"):
        ix = np.flatnonzero(sectors == sector)
        cycles = []
        for j in range(1, 60):
            t = EPOCH + j * PERIOD
            if ((g.Start < t + 1 / 12) & (g.End > t - 1 / 12)).any():
                cycles.append(j)
        assert len(cycles) <= 1 and len(ix) <= 1
        vis = len(ix) == 1
        rows.append(
            {
                "sector": sector,
                "cycle": cycles[0] if cycles else 0,
                "on_chip": vis,
                "camera": cameras[ix[0]] if vis else 0,
                "ccd": ccds[ix[0]] if vis else 0,
                "col": x[ix[0]] if vis else np.nan,
                "row": y[ix[0]] if vis else np.nan,
            }
        )
    p = pd.DataFrame(rows)
    print(p[p.cycle > 0].to_string(index=False))
    assert p.loc[(p.cycle > 0) & p.on_chip, "sector"].tolist() == [89, 97, 98]
    p.to_csv(ROOT / "geometry.csv", index=False)


if __name__ == "__main__":
    run()
