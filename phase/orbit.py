"""Time conversion and low-order phase models for the spectroscopic orbit."""

import astropy.units as u
import numpy as np
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
P = 0.30992678
E_P = 0.00000048
T0 = 2458357.72859
E_T0 = 0.00029
F = 1 / P
RA, DEC = 91.3751525, 60.8194011


def bjds(mjd):
    times = Time(mjd, format="mjd", scale="utc")
    direction = SkyCoord(RA, DEC, unit="deg")
    light = (
        get_body_barycentric("earth", times).dot(direction.cartesian) / c
    ).to_value(u.day)
    return times.tdb.jd + light


def phase(t):
    return np.remainder((t - T0) / P, 1)


def phase_err(t):
    return np.hypot(E_T0 / P, (t - T0) * E_P / P**2)


def harmonics(t, freq=F, order=1):
    theta = 2 * np.pi * freq * (t - T0)
    return np.column_stack(
        [trig(h * theta) for h in range(1, order + 1) for trig in (np.cos, np.sin)]
    )


def polar(a, b):
    return np.hypot(a, b), np.remainder(np.arctan2(b, a) / (2 * np.pi), 1)
