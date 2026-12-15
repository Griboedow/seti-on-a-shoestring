"""Common definitions shared by wing fits, scan tests and verification."""

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

from prepare import ROOT

iers.conf.auto_download = False

MEANS = {
    ("four", 1): 198.53251,
    ("three", 1): 199.727672,
    ("four", 2): 132.2012,
    ("three", 2): 133.735075,
}
PK = {"four": 0.933676, "three": 0.959413}
INJECT = {
    ("four", 1): 9.36175971198 / MEANS["four", 1],
    ("three", 1): 9.36175971198 * 7.51404832 / 7.40739563 / MEANS["three", 1],
    ("four", 2): 0.056,
    ("three", 2): 0.0562,
}
MAG = {1: 7.967, 2: 7.777}
F0 = {1: 309540.0, 2: 171787.0}
RADII = {"primary": 2.0, "inner": 1.5, "outer": 2.5}
XX, YY = np.meshgrid(np.arange(-8, 9), np.arange(-8, 9))


def apparent(mjd):
    """Gaia J2016 coordinates, linear proper motion and geocentric parallax."""
    t = Time(mjd, format="mjd", scale="utc")
    ra, dec = np.deg2rad([91.3751525, 60.8194011])
    east = np.array([-np.sin(ra), np.cos(ra), 0])
    north = np.array(
        [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    )
    r = get_body_barycentric("earth", t).xyz.to_value("au")
    dra = (
        ((t.tdb.jyear - 2016) * 290.189 - 61.4262448 * (r @ east)) / 3.6e6 / np.cos(dec)
    )
    ddec = ((t.tdb.jyear - 2016) * (-788.782) - 61.4262448 * (r @ north)) / 3.6e6
    return np.rad2deg(ra) + dra, np.rad2deg(dec) + ddec


def save(df, name):
    df.to_csv(ROOT / name, index=False, float_format="%.11g", lineterminator="\n")
