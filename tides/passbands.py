"""Band-integrated PHOENIX intensity, thermal response and Doppler derivatives."""

import io
import zipfile
from functools import cache, lru_cache

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.io.votable import parse_single_table
from scipy.interpolate import RectBivariateSpline

from retrieve import ATMOS, PARENT, ROOT, SCR, name_at

SPEED = 299792.458
MSTAR = 0.27
RSTAR = 0.29
TSTAR = 3220.0
WD0 = 0.80356235266
CLOCK = (
    pd.read_csv(PARENT / "epoch/fits.csv")
    .query("mode=='joint' and band=='rv' and not elliptic")
    .iloc[0]
)
PERIOD = CLOCK.period
T0 = CLOCK.epoch
K = CLOCK.amplitude


def planck(w, t):
    # F_lambda up to a shared constant, wavelengths in nm.
    return (1000 / w) ** 5 / np.expm1(1.43877688e7 / (w * t))


@cache
def response(band):
    if band == "TESS":
        return np.loadtxt(SCR / "tess.csv", delimiter=",", skiprows=7).T
    if band == "W2":
        wave, resp = np.loadtxt(SCR / "RSR-W2.txt", usecols=(0, 1)).T
        return wave * 1000, resp
    if band == "RP":
        with zipfile.ZipFile(SCR / "e3.zip") as z:
            fn = next(
                x
                for x in z.namelist()
                if x.endswith("/passband.dat") and not x.startswith("__MAC")
            )
            wave, resp = np.loadtxt(io.BytesIO(z.read(fn)), usecols=(0, 5)).T
        return wave, np.where(resp > 1, 0, resp)
    raise ValueError(band)


def photons(band, w, spectrum, boost=1.0):
    # For F_lambda,obs(lambda) = D^5 F_lambda,rest(D lambda), change variables
    # to the rest wavelength. Only the response moves relative to its samples.
    waves, trans = response(band)
    filt = boost**3 * w * np.interp(w / boost, waves, trans, left=0, right=0)
    return np.trapezoid(spectrum * filt, w, axis=-1)


def doppler(band, w, spectrum, vel=K):
    D = np.sqrt((1 + vel / SPEED) / (1 - vel / SPEED))
    return (photons(band, w, spectrum, D) - photons(band, w, spectrum, 1 / D)) / (
        2 * (vel / SPEED) * photons(band, w, spectrum)
    )


@lru_cache(maxsize=1)
def spectral_grid():
    rows = {}
    wav = None
    for t, g in ATMOS:
        with fits.open(SCR / name_at(t, g), memmap=False) as ff:
            h = ff[0].header
            assert h["PHXTEFF"] == t and h["PHXLOGG"] == g and h["CUNIT1"] == "Angstrom"
            x = (h["CRVAL1"] + np.arange(h["NAXIS1"]) * h["CDELT1"]) / 10
            mu = ff[1].data.astype(float)
            intens = ff[0].data.astype(float)
            if wav is not None:
                assert np.array_equal(x, wav)
            wav = x
            # Disk integral, used for the beaming coefficient and the short XP tail.
            f_lambda = np.trapezoid(intens * mu[:, None], mu, axis=0)
            rows[t, g] = {
                "mu": mu,
                "flux": f_lambda,
                "TESS": photons("TESS", x, intens),
                "W2": photons("W2", x, intens),
            }
    return wav, rows


@cache
def atmosphere(band):
    _, grid = spectral_grid()
    # Angular nodes are denser near the atmosphere's edge.
    mu = np.linspace(0, 1, 1001)

    def get(t, g):
        record = grid[t, g]
        return np.interp(mu, record["mu"], record[band], left=0.0)

    i = get(3200, 5.0)
    scale = i[-1]
    d_t = (get(3300, 5.0) - get(3100, 5.0)) / np.log(3300 / 3100)
    d_g = (get(3200, 5.5) - get(3200, 4.5)) / np.log(10.0)
    return mu, i / scale, d_t / scale, d_g / scale


@cache
def wd(wdm=WD0):
    data = pd.read_csv(PARENT / "photocentre/atmosphere.csv").sort_values("mass")
    assert data.mass.min() <= wdm <= data.mass.max()

    def val(k):
        return float(np.interp(wdm, data.mass, data[k]))

    t = val("temp_K")
    g = val("log_g")
    grid = np.loadtxt(SCR / "Table_DA", skiprows=2)
    cols = (
        (SCR / "Table_DA").read_text().splitlines()[1].replace("log g", "log_g").split()
    )
    gv, tv = np.unique(grid[:, 1]), np.unique(grid[:, 0])
    mag = float(
        RectBivariateSpline(
            gv, tv, grid[:, cols.index("W2")].reshape(len(gv), len(tv))
        )(g, t).item()
    )
    # Scale the stellar W2 model by the prior photospheric estimate. Add any
    # dilution by the 2010 excess separately when comparing with the data.
    fwd2 = 10 ** (0.4 * (7.84 - mag)) * (61.2778 / 100) ** 2
    return {"Twd": t, "logg": g, "RP": val("RP_fraction"), "W2": fwd2}


@lru_cache(maxsize=1)
def xp():
    with zipfile.ZipFile(SCR / "xpdr3.zip") as z:
        file = z.namelist()[0]
        assert "1005873614080407296" in file
        d = parse_single_table(io.BytesIO(z.read(file))).to_table()
    return np.asarray(d["wavelength"], float), np.asarray(d["flux"], float)


@cache
def star_spectrum(mass=WD0, extension="phoenix"):
    # Extend the few percent of the TESS response beyond Gaia's 1020 nm end.
    q = wd(mass)
    w, grid = spectral_grid()
    x, fx = xp()
    keep = (w >= x.min()) & (w <= 1120.0)
    grid_flux = grid[3200, 5.0]["flux"][keep]
    w = w[keep]
    wc = planck(w, q["Twd"])
    core = (w >= 990) & (w <= 1020)
    if extension == "phoenix":
        extrap = grid_flux
    elif extension == "planck":
        extrap = planck(w, TSTAR)
    elif extension == "flat":
        extrap = np.ones_like(w)
    else:
        raise ValueError(extension)
    total = np.interp(w, x, fx)
    scale = np.median(total[core]) / np.median(extrap[core])
    total[w > 1020] = extrap[w > 1020] * scale
    wd_flux = wc * (q["RP"] * photons("RP", w, total) / photons("RP", w, wc))
    return w, total, wd_flux


@cache
def beaming(band, mass=WD0):
    info = wd(mass)
    w, grid = spectral_grid()
    ph = grid[3200, 5.0]["flux"]
    model = doppler(band, w, ph)
    if band == "TESS":
        xpwave, total, wdflux = star_spectrum(mass)
        frac = photons(band, xpwave, wdflux) / photons(band, xpwave, total)
        empirical = doppler(band, xpwave, total - wdflux)
        beam = empirical
    else:
        frac = info["W2"]
        empirical = np.nan
        beam = model
    bwd = doppler(band, w, planck(w, info["Twd"]))
    return {
        "band": band,
        "mass": mass,
        "b_phoenix": model,
        "b_xp": empirical,
        "b_m": beam,
        "b_planck": doppler(band, w, planck(w, TSTAR)),
        "b_wd": bwd,
        "wd_frac": frac,
        "amp_ppm": 1.0e6 * (beam * (1 - frac) - bwd * frac * MSTAR / mass) * K / SPEED,
    }


def diagnostics():
    rows = []
    archive = []
    for band in ["TESS", "W2"]:
        mu, i, dt, dg = atmosphere(band)

        def mean(v, mu=mu, i=i):
            return np.trapezoid(v * mu, mu) / np.trapezoid(i * mu, mu)

        for mass in [0.64, WD0, 1.03]:
            entry = beaming(band, mass)
            entry.update(
                temp_response=mean(dt),
                gravity_response=mean(dg),
                gdc=mean(0.08 * dt + dg),
            )
            if band == "TESS":
                for tag in ("phoenix", "planck", "flat"):
                    w, f, b = star_spectrum(mass, tag)
                    entry["b_xp_" + tag] = doppler(band, w, f - b)
                    out = np.where(w > 1020, f, 0.0)
                    entry["tail_" + tag] = photons(band, w, out) / photons(band, w, f)
            rows.append(entry)
        for a, b, c, d in zip(mu, i, dt, dg):
            archive.append((band, a, b, c, d))
    df = pd.DataFrame(rows)
    print(df.round(6).to_string(index=False))
    df.to_csv(
        ROOT / "passbands.csv", index=False, float_format="%.11g", lineterminator="\n"
    )
    pd.DataFrame(archive, columns=["band", "mu", "I", "dI_dlnT", "dI_dlng"]).to_csv(
        ROOT / "intensity.csv.gz",
        index=False,
        float_format="%.11g",
        lineterminator="\n",
        compression={"method": "gzip", "mtime": 0},
    )


if __name__ == "__main__":
    diagnostics()
