"""Predetermined Keplerian templates, independent of all line measurements.

The positive velocity axis points away from the observer. The model uses
the standard inferior-conjunction epoch, not the time of pericenter.
Only NumPy and the standard library are needed for velocity_kms.
"""

from dataclasses import dataclass, replace

import numpy as np

GM_SUN = 1.3271244e11  # IAU 2015 nominal solar mass parameter, km^3 s^-2
DAY_S = 86400.0
TAU = 2 * np.pi
C = 299792.458  # km/s


@dataclass(frozen=True)
class Orbit:
    period: float  # days
    tc: float  # time of inferior conjunction, BJD_TDB
    ecc: float
    omega: float  # degrees, stellar RV convention explained in README
    inc: float  # degrees
    mstar: float  # solar masses
    kstar: float  # single-planet reflex semi-amplitude, m/s

    @property
    def w(self):
        return np.deg2rad(self.omega)

    @property
    def krel(self):
        """Relative orbital RV semi-amplitude in km/s, including mass ratio."""
        if not (0 <= self.ecc < 1 and self.period > 0 and self.mstar > 0):
            raise ValueError(
                "An elliptic orbit and positive period and mass are required"
            )
        base = (TAU * GM_SUN * self.mstar / (self.period * DAY_S)) ** (1 / 3)
        base *= np.sin(np.deg2rad(self.inc)) / np.sqrt(1 - self.ecc**2)
        # q = Mp/Mstar = Kstar / (Krel - Kstar). Here q < 0.0002.
        k = base
        for _ in range(4):
            k = base * (k / (k - self.kstar / 1000)) ** (1 / 3)
        return k


# Mukherjee et al. (2025) Table 2, Rosenthal et al. (2021) Table 2,
# and the small mass-ratio correction from Lanotte et al. (2014).
GJ = Orbit(2.643897528, 2454873.015821, 0.1634, 327.31, 86.87, 0.441, 17.59)
# Benneke et al. (2019) Table 2: 2457725.551189 BJD_UTC -> BJD_TDB.
# Shape and inclination from Cloutier et al. (2019) Table 3.
# Turtelboom et al. (2026) Table 4 supplies the host mass.
H, K = 0.30, -0.05
K2 = Orbit(
    32.940045,
    2457725.5519781564,
    H**2 + K**2,
    np.degrees(np.arctan2(K, H)),
    89.5785,
    0.44,
    2.75,
)
# Sarkis et al. (2018), Table 3. Their angle is in *radians*.
K2_ALT = replace(K2, ecc=0.20, omega=np.degrees(-0.10), kstar=3.55)
MODELS = {
    ("GJ 436 b", "primary"): GJ,
    ("K2-18 b", "primary"): K2,
    ("K2-18 b", "sarkis"): K2_ALT,
}


def mean_at_true(nu, e):
    """Mean anomaly (radians) for a given true anomaly (radians)."""
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    return E - e * np.sin(E)


def true_anomaly(orbit, bjd_tdb):
    """Solve Kepler's equation using the inferior-conjunction convention."""
    e = orbit.ecc
    t = np.asarray(bjd_tdb, dtype=float)
    m0 = mean_at_true(np.pi / 2 - orbit.w, e)
    m = (m0 + TAU * (t - orbit.tc) / orbit.period + np.pi) % TAU - np.pi
    E = np.where(e < 0.8, m, np.copysign(np.pi, m))
    for _ in range(16):
        d = (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
        E -= d
        if np.all(np.abs(d) < 1e-13):
            break
    else:
        raise ArithmeticError("Kepler solver failed to converge. Check BJD input.")
    return np.arctan2(np.sqrt(1 - e * e) * np.sin(E), np.cos(E) - e)


def stellar_shape(orbit, bjd_tdb):
    """Dimensionless factor multiplying the *positive* stellar K in RV fits."""
    return np.cos(true_anomaly(orbit, bjd_tdb) + orbit.w) + orbit.ecc * np.cos(orbit.w)


def relative(orbit, bjd_tdb):
    """Planet minus star in km/s along the receding axis."""
    return -orbit.krel * stellar_shape(orbit, bjd_tdb)


def velocity_kms(planet, bjd_tdb, model="primary", *, frame="relative"):
    """Return red-positive km/s at scalar or array BJD_TDB arrival times.

    planet is 'GJ 436 b' or 'K2-18 b'. Only the latter has model='sarkis'.
    frame='relative' gives planet minus star. frame='planet' gives the
    planet about the isolated pair barycenter. Neither contains a systemic
    velocity or an observatory correction. No photon-delay correction.
    """
    try:
        o = MODELS[planet, model]
    except KeyError as exc:
        raise ValueError(f"No frozen template for {(planet, model)}") from exc
    if frame not in ("relative", "planet"):
        raise ValueError("frame must be 'relative' or 'planet'")
    k = o.krel if frame == "relative" else o.krel - o.kstar / 1000
    return -k * stellar_shape(o, bjd_tdb)


def eclipse_phase(o):
    """Secondary phase under the adopted conjunction convention, no light time."""
    m0 = mean_at_true(np.pi / 2 - o.w, o.ecc)
    m1 = mean_at_true(3 * np.pi / 2 - o.w, o.ecc)
    return ((m1 - m0) / TAU) % 1
