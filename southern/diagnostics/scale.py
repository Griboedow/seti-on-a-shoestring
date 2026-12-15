"""Check historical drift anchors and illustrate the scale of a real deficit."""

from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.constants import c, k_B
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parents[2]
a = (
    pd.read_csv(ROOT / "network" / "selected.csv")
    .query("name=='HIP113368'")
    .sort_values("freq")
)
n = SkyCoord("22h57m39.04625s", "-29d37m20.0533s").cartesian.xyz.value
gbt = EarthLocation.from_geocentric(882589.638, -4924872.319, 3943729.355, unit=u.m)
assert len(a) == 2
print("GBT Hz, measured, inertial estimate, geocentric estimate [Hz/s]")
for row in a.itertuples():
    # 300 s finite difference as in network/filter.py. Fixed J2000 direction
    # suffices to compare the slopes to 0.001 Hz/s. No fitting.
    t = Time(row.mjd + np.array([0.0, 300.0]) / 86400.0, format="mjd", scale="utc")
    spin = gbt.get_gcrs_posvel(t)[1].xyz.to_value(u.m / u.s).T @ n
    drift = (spin[1] - spin[0]) * row.freq / (300 * c.value)
    print(row.freq, row.drift, row.predicted_drift, drift)

# Illustration only. Neither the system temperature nor a sky line is measured.
depth = 0.006
dish_area = np.pi * 32.0**2
print(
    "Ideal 64 m dish, missing Jy per K of system temperature",
    2 * k_B.value * depth / dish_area * 1e26,
)
for f in 2 * a.freq:
    omega = depth * (c.value / f) ** 2 / dish_area
    rho = np.rad2deg(np.sqrt(omega / np.pi)) * 3600
    print(
        f,
        "Hz, disk radius in arcsec and AU at 7.68 pc",
        rho,
        rho * 7.68,
        "three channels in m/s",
        c.value * 2.793967724 * 3 / f,
    )
