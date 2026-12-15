"""Positive timing control using ordinary transits in the compact aperture."""
import numpy as np
import pandas as pd

from geometry import scenarios, times
from orbit import NAME, photometry, tracks
from sources import CACHE


def main():
    q = photometry()
    with np.load(CACHE / "compact.npz") as f:
        target = f["target"]
    with np.load(CACHE / "diagnostic_pixels.npz") as f:
        flare = f["flare"]
    t = times()
    _, path = tracks()
    tr = pd.read_csv("transit_check.csv")
    scenario = scenarios()
    radius = scenario["rstar"][-1]
    rp = scenario["radius"][-1]
    cosi = scenario["cosi"][-1]
    x, z = np.moveaxis(path(t), -1, 0)
    separation = np.hypot(x, z * cosi)
    inside = (z > 0) & (separation < (radius - rp))
    off = (z < 0) | (separation > 1.30 * radius)
    clean = ((q["SAP_QUALITY"] == 0) & np.isfinite(target) & ~flare)
    records = []
    for r in tr.itertuples():
        j = NAME.index(r.planet)
        keep = clean & np.all(np.delete(off, j, axis=1), axis=1)
        minutes = (t-r.model)*1440.
        center = keep & inside[:, j] & (abs(minutes) < 70.)
        before = keep & off[:, j] & (minutes > -98.) & (minutes < -58.)
        after = keep & off[:, j] & (minutes < 98.) & (minutes > 58.)
        if min(before.sum(), after.sum(), center.sum()) < 15:
            continue
        baseline = (np.median(target[before]) + np.median(target[after])) / 2.
        depth = 1.e6*(1.-np.median(target[center])/baseline)
        records.append(dict(planet=r.planet, center=r.model, samples=int(center.sum()),
                            measured_ppm=depth, geometric_ppm=1.e6*(rp[j]/radius)**2))
    events = pd.DataFrame(records)
    events.to_csv("transit_pixels.csv", index=False, float_format="%.11g")
    rng = np.random.default_rng(81483)
    stats = []
    for planet, rows in events.groupby("planet"):
        y = rows.measured_ppm.to_numpy()
        simulated = np.median(rng.choice(y, (9999, len(y))), axis=1)
        lo, hi = np.quantile(simulated, [.025,.975])
        stats.append(dict(planet=planet, n=len(y), median_depth_ppm=np.median(y), lower=lo, upper=hi,
                          geometric_ppm=rows.geometric_ppm.iloc[0], positive=int((y>0).sum())))
    df = pd.DataFrame(stats)
    df.to_csv("transit_recovery.csv", index=False, float_format="%.9g")
    print(df.round(1).to_string(index=False))
    print("Transit count", len(events), "with positive depth", (events.measured_ppm > 0).sum())


if __name__ == "__main__":
    main()
