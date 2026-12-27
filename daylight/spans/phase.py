"""Fixed-phase diagnostic using the 9.368 d period of VSX 10848420."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import CubicHermiteSpline

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "isolated" / "baseline"
SOURCE = 2253088376890879488


def run():
    r = pd.read_csv(OLD / "ranked.csv").set_index("source_id").loc[SOURCE]
    d = pd.read_csv(HERE / "curves.csv.gz").query("source_id==@SOURCE")
    with np.load(HERE.parents[1] / "footprints/trajectory.npz") as f:
        state = f["state"]
    orbit = CubicHermiteSpline(state[:, 0], state[:, 1:4], state[:, 4:7], extrapolate=False)
    t = r.tdb + d.hours.to_numpy() / 24
    a, b = np.radians([r.ra_now, r.dec_now])
    unit = np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)])
    bjd = t + orbit(t) @ unit * 499.004783836 / 86400
    flux = d[["simple", "fitted"]].to_numpy() / d.expected.iloc[0]
    rows = []
    for cycle in np.arange(-5.0, 5.5, 0.5):
        center = r.bjd + cycle * 9.368
        if not bjd.min() <= center <= bjd.max():
            continue
        dt = (bjd - center) * 24
        central, left, right = [
            flux[k & np.isfinite(flux).all(1)]
            for k in (abs(dt) <= 2, (dt >= -20) & (dt <= -10), (dt >= 10) & (dt <= 20))
        ]
        usable = len(central) >= 4 and min(len(left), len(right)) >= 8
        loss = (
            np.minimum(np.median(left, 0), np.median(right, 0)) - np.median(central, 0)
            if usable
            else np.full(2, np.nan)
        )
        rows.append(
            [
                cycle,
                center,
                len(left),
                len(central),
                len(right),
                usable,
                *loss,
                usable and min(loss) >= 0.5,
            ]
        )
    x = pd.DataFrame(
        rows, columns=["cycle", "bjd", "before", "n", "after", "usable", "simple", "fitted", "pass"]
    )
    print(x.to_string(index=False))
    x.to_csv(HERE / "phase.csv", index=False, float_format="%.14g")


if __name__ == "__main__":
    run()
