"""Average echo harmonics over each exposure and refit the ordinary pulse."""

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.constants import c
from scipy.optimize import brentq

from reduce import HERE

TSUN = 4.925490947e-6
MASS = 1.4
K = 64
NPHI = 8192
NSTEP = 131072
LAG_BINS = 8192
FACTORS = np.array([0.1, 1, 3, 10, 30, 100])
COS = (np.arange(16) + 0.5) / 16
SEED = 100417


def read():
    visits = pd.read_csv(HERE / "integrations.csv.gz")
    with np.load(HERE / "measurements.npz") as data:
        raw = data["gof_snr"]
        standard = data["profiles"]
        p = {k: float(data[k]) for k in data if data[k].ndim == 0}
    p["seconds"] = p["PB"] * 86400
    return visits, raw, standard, p


def cycles(mjd, p):
    lon, lat, eps = np.deg2rad([p["ELONG"], p["ELAT"], 23.439291111])
    v = np.array([np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)])
    n = np.array(
        [
            v[0],
            v[1] * np.cos(eps) - v[2] * np.sin(eps),
            v[1] * np.sin(eps) + v[2] * np.cos(eps),
        ]
    )
    t = Time(mjd, format="mjd", scale="utc").tdb
    lt = (
        n @ get_body_barycentric("earth", t, ephemeris="builtin").xyz.to_value("m")
    ) / c
    orbit = (t.mjd + lt / 86400 - p["TASC"]) / p["PB"]
    return orbit - p["A1"] * np.sin(2 * np.pi * orbit) / p["seconds"]


def separation(sine, p):
    f = 4 * np.pi**2 * p["A1"] ** 3 / (TSUN * p["seconds"] ** 2)
    companion = brentq(
        lambda m: (sine * m) ** 3 / (m + MASS) ** 2 - f, 1.0e-6, 1, xtol=1.0e-15
    )
    return companion, p["A1"] * (companion + MASS) / (sine * companion)


def template(standard):
    z = np.abs(np.fft.rfft(standard, axis=-1)[:, 1:]) ** 2
    z[:, -1] *= 0.5
    fraction = z[:, :K].sum(axis=-1) / z.sum(axis=-1)
    assert fraction.min() > 0.999
    return z[:, :K] / z[:, :K].sum(axis=-1, keepdims=True), fraction


def response(phase, duration, p, sine, a, shift=0, nstep=NSTEP):
    """Time integral via a linearly interpolated histogram of pulse phase."""
    harmonic = np.arange(1, K + 1)
    correction = np.sinc(harmonic / LAG_BINS) ** 2
    step = (np.arange(nstep) + 0.5) / nstep - 0.5
    values = []
    assert (
        K * p["F0"] * a * sine * 2 * np.pi * duration.max() / p["seconds"] < nstep / 2
    )
    for start, length in zip(phase, duration, strict=True):
        angle = 2 * np.pi * (start % 1 - shift + step * length / p["seconds"])
        turns = a * p["F0"] * (1 - sine * np.sin(angle))
        u = LAG_BINS * (turns - np.floor(turns))
        lo = u.astype(np.int64)
        frac = u - lo
        bins = np.bincount(lo, weights=1 - frac, minlength=LAG_BINS)
        bins += np.roll(np.bincount(lo, weights=frac, minlength=LAG_BINS), 1)
        values.append(np.fft.rfft(bins)[1 : K + 1] / (nstep * correction))
    return np.array(values)


def overlap(spectrum):
    """Real circular cross-correlation with the standard, in template norm units."""
    zero = np.zeros((*spectrum.shape[:-1], 1))
    return (NPHI / 2) * np.fft.irfft(
        np.concatenate((zero, spectrum), axis=-1), n=NPHI, axis=-1
    )


def residual(standard_corr, h, w, offset, factors):
    """Refit baseline, circular lag and nonnegative template amplitude."""
    power = (w * np.abs(h) ** 2).sum(axis=-1)
    extra = np.exp(-2j * np.pi * offset * np.arange(1, K + 1))
    echo = overlap(h * w * extra)
    E = []
    for f in factors:
        v = standard_corr + f * echo
        idx = np.argmax(v, axis=-1)
        rows = np.arange(len(v))
        best = v[rows, idx]
        left = v[rows, idx - 1]
        right = v[rows, (idx + 1) % NPHI]
        denom = 2 * best - left - right
        peak = best + (right - left) ** 2 / (8 * np.maximum(denom, 1e-14))
        E.append(
            np.maximum(
                0, 1 + 2 * f * echo[:, 0] + f * f * power - np.maximum(peak, 0) ** 2
            )
        )
    return np.array(E)


def run():
    visits, _, profiles, p = read()
    orbit = cycles(visits.mjd.to_numpy(), p)
    weights, frac = template(profiles)
    bands = visits.band.to_numpy()
    w = weights[bands]
    direct = overlap(w)
    offsets = np.random.default_rng(SEED).random((len(COS), 8))
    trial = []
    cells = []
    gain = []
    for number, cosine in enumerate(COS):
        sine = np.sqrt(1 - cosine**2)
        m, a = separation(sine, p)
        cells.append(
            {
                "index": number,
                "cosine": cosine,
                "incl_deg": np.rad2deg(np.arccos(cosine)),
                "companion_solar": m,
                "a_ltsec": a,
                "max_path_speed_kms": 2 * np.pi * sine * a * c / (1000 * p["seconds"]),
            }
        )
        actual = response(orbit, visits.duration.to_numpy(), p, sine, a)
        shifted = response(orbit, visits.duration.to_numpy(), p, sine, a, shift=0.25)
        gain.append(np.sum(w * np.abs(actual) ** 2, axis=-1))
        for phase in offsets[number]:
            E = residual(direct, actual, w, phase, FACTORS)
            wrong = residual(direct, shifted, w, phase, [30])
            trial.append(np.vstack([E, wrong]))
        print("inclination", number, flush=True)
    np.savez_compressed(
        HERE.parent / "scratch" / "orbital_echo.npz",
        cycles=orbit,
        energy=np.array(trial),
        gain=np.array(gain),
        offsets=offsets,
    )
    pd.DataFrame(cells).to_csv(HERE / "geometry.csv", index=False, float_format="%.11g")
    apertures = []
    for band in [0, 1]:
        freq = p["nu" + str(band)]
        wavelength = c / (1.0e6 * freq)
        distance = np.median([q["a_ltsec"] for q in cells]) * c
        for f in FACTORS:
            area = wavelength * distance * np.sqrt(f)
            apertures.append(
                {
                    "band": band,
                    "MHz": freq,
                    "retained_power": frac[band],
                    "flux_ratio": f,
                    "distance_km": distance / 1000,
                    "area_km2": area / 1e6,
                    "diameter_km": 2 * np.sqrt(area / np.pi) / 1000,
                }
            )
    pd.DataFrame(apertures).to_csv(
        HERE / "apertures.csv", index=False, float_format="%.11g"
    )


if __name__ == "__main__":
    (HERE.parent / "scratch").mkdir(exist_ok=True)
    run()
