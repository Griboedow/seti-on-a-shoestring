"""Select the Kepler hosts using ephemerides only."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"

def cohort():
    a = pd.read_csv(ROOT.parent / "transits/koi.csv.gz", low_memory=False)
    seen = set(pd.read_csv(ROOT.parent / "transits/mast_files.csv").kic)
    seen.update(pd.read_csv(ROOT.parent / "timing/lightcurves.csv").KIC)
    planets = a.loc[(a.koi_disposition == "CONFIRMED") & (a.koi_period < 60) &
                    (a.koi_model_snr > 15) & (a.koi_smass > 0) & (a.koi_srad > 0) &
                    ~a.kepid.isin(seen)].copy()
    planets = planets.loc[planets.duplicated("kepid", keep=False)].sort_values(["kepid", "koi_period"])
    assert planets[["koi_depth", "koi_duration", "koi_time0bk", "koi_impact"]].notna().all().all()
    # Median stellar parameters within the system. Radius proxies ignore limb darkening.
    group = planets.groupby("kepid")
    mass = group.koi_smass.transform("median")
    radius = group.koi_srad.transform("median")
    planets["a_R"] = (1.3271244e20 * mass * (planets.koi_period * 86400 / (2 * np.pi))**2)**(1/3) / (radius * 6.957e8)
    planets["r_R"] = np.sqrt(planets.koi_depth * 1.e-6)
    assert (planets.a_R > planets.koi_impact).all()
    mask = a.loc[a.kepid.isin(planets.kepid) & a.koi_duration.gt(0) &
                 a.koi_period.gt(0) & a.koi_time0bk.notna(),
                 ["kepid", "kepoi_name", "koi_disposition", "koi_period", "koi_time0bk", "koi_duration"]]
    return planets, mask.sort_values(["kepid", "koi_period"])

if __name__ == "__main__":
    planets, mask = cohort()
    n = planets.groupby("kepid").size()
    print(len(n), len(planets), (n*(n-1)).sum(), len(mask))
    planets.to_csv(ROOT / "planets.csv", index=False, float_format="%.14g", lineterminator="\n")
    mask.to_csv(ROOT / "mask.csv", index=False, float_format="%.14g", lineterminator="\n")
