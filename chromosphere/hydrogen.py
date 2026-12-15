"""Descriptive velocity check using two LAMOST spectra and one FAST spectrum."""

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit

from sources import C, optical_files, phase, phase_err, tracks

iers.conf.auto_download = False
A_HA = 6562.801
V_HA = 6564.61
TARGET = SkyCoord(91.3751525, 60.8194011, unit="deg")
FIELD_QUERY = "select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',91.37515,60.8194,0.01)) order by phot_g_mean_mag"


def field():
    from sources import download

    table = pd.read_csv(
        download(
            "neigh.csv",
            "https://gea.esac.esa.int/tap-server/tap/sync",
            {
                "request": "doQuery",
                "lang": "ADQL",
                "format": "csv",
                "query": FIELD_QUERY,
            },
        )
    )
    t = Time(["2013-02-18", "2013-12-27"], format="iso")
    for ti in t.jyear:
        d = ti - 2017.5
        ra = table.ra + d * table.pmra / 3.6e6 / np.cos(np.deg2rad(table.dec))
        dec = table.dec + d * table.pmdec / 3.6e6
        sep = (
            SkyCoord(ra, dec, unit="deg")
            .separation(SkyCoord(91.374195, 60.820653, unit="deg"))
            .arcsec
        )
        print("Year", ti, "Gaia offsets from LAMOST pointing in arcsec", np.sort(sep))


def bjd(t):
    light = (get_body_barycentric("earth", t).dot(TARGET.cartesian) / c).to_value(u.day)
    return t.tdb.jd + light


def gauss(v, base, slope, ampl, center, sigma):
    return base + slope * (v / 500) + ampl * np.exp(-0.5 * ((v - center) / sigma) ** 2)


def fit(v, y, err, h=600.0, use_errors=True):
    take = (abs(v) <= h) & np.isfinite(y) & np.isfinite(err) & (err > 0)
    vv, yy, ee = v[take], y[take], err[take]
    cont = np.median(yy)
    initial = [cont, 0.0, np.max(yy) - cont, vv[np.argmax(yy)], 70.0]
    fitted, cov = curve_fit(
        gauss,
        vv,
        yy,
        p0=initial,
        bounds=(
            [0.0, -np.inf, 0.0, -350.0, 20.0],
            [np.inf, np.inf, np.inf, 350.0, 180.0],
        ),
        sigma=ee if use_errors else np.ones_like(ee),
        absolute_sigma=use_errors,
    )
    chi = np.sum(((gauss(vv, *fitted) - yy) / ee) ** 2) / (len(vv) - 5)
    se = np.sqrt(cov[3, 3]) * np.sqrt(max(1, chi))
    return fitted, se, chi


def sky_check(x, sky):
    checks = []
    for rest in (5577.338, 6300.304, 6363.776):
        v = C * (x / rest - 1)
        pars = fit(v, sky, np.ones_like(sky), h=420.0)[0]
        checks.append(pars[3])
    print(
        "FAST night-sky O I residuals for topocentric air in km/s", np.round(checks, 2)
    )
    return checks


def read(key, path):
    with fits.open(path) as f:
        h = f[0].header
        if key == "FAST":
            y, _, sky, err = f[0].data[:, 0].astype(float)
            x = h["CRVAL1"] + (np.arange(len(y)) + 1 - h["CRPIX1"]) * h["CD1_1"]
            t = Time(h["MJD"], format="mjd", scale="utc")
            rest, bc = A_HA, h["BCV"]
            sky_check(x, sky)
            catalog = h["CZXC"]
            assert h["OBJECT"] == "LSPMJ0605+6049"
        else:
            assert h["HELIO"] and h["VACUUM"] and h["OBSID"] == int(key)
            d = f[1].data[0]
            x, y, ivar = (d[k].astype(float) for k in ["WAVELENGTH", "FLUX", "IVAR"])
            err = 1 / np.sqrt(np.where(ivar > 0, ivar, np.nan))
            assert not np.any(d["ORMASK"][abs(x - V_HA) < 18])
            t = Time(h["DATE-OBS"], format="isot", scale="utc")
            rest, bc = V_HA, 0.0
            catalog = h["Z"] * C
        # The heliocentric versus barycentric difference is immaterial here.
        v = C * (x / rest - 1) + bc
        return t, h["EXPTIME"], v, y, err, catalog, rest


def compare_spectra(records):
    # Added as a diagnostic after seeing the H-alpha profiles. No H-alpha pixels.
    # Work in log wavelength relative to the appropriate air/vacuum H-alpha
    # centre. Residual differential refraction is small on the resolution scale.
    grid = np.arange(-28000.0, 39000.0, 10.0)
    wl = V_HA * np.exp(grid / C)
    windows = [(6020.0, 6250.0), (6380.0, 6530.0), (6600.0, 6840.0), (7000.0, 7150.0)]
    use = np.any([(a < wl) & (wl < b) for a, b in windows], axis=0)
    spectra = []
    for key, v, y in records:
        x = C * np.log1p(v / C)
        s = np.interp(grid, x, y)
        filt = gaussian_filter1d(s, 6)
        ratio = filt / gaussian_filter1d(filt, 45) - 1
        spectra.append(ratio)
    rows = []
    for i in [0, 1]:
        shifts = np.arange(-300.0, 301.0, 2.0)
        for lo, hi in windows + [(0.0, 0.0)]:
            take = use if lo == 0 else (lo < wl) & (wl < hi)

            def corr(dv, take=take, i=i):
                a = np.interp(grid[take] + dv, grid, spectra[2])
                return np.corrcoef(spectra[i][take], a)[0, 1]

            cc = np.array([corr(dv) for dv in shifts])
            rows.append(
                {
                    "lamost_id": records[i][0],
                    "band": "all" if lo == 0 else f"{int(lo)}-{int(hi)}",
                    "fast_minus_lamost_kms": shifts[np.argmax(cc)],
                    "peak": cc.max(),
                }
            )
    data = pd.DataFrame(rows)
    print(data.to_string(index=False))
    data.to_csv("optical_alignment.csv", index=False, float_format="%.8g")


def main():
    field()
    rows = []
    spectra = []
    for key, path in optical_files():
        time, exp, v, y, err, cat, rest = read(key, path)
        t = bjd(time)
        p = phase(t)
        m, w = tracks(p)
        pars, se, chi = fit(v, y, err)
        base, slope, height, rv, sig = pars
        variations = [
            fit(v, y, err, h, weights)[0][3]
            for h in (450.0, 600.0, 800.0)
            for weights in (True, False)
        ]
        ew = -height * sig * np.sqrt(2 * np.pi) * rest / (base + slope * rv / 500) / C
        spectra.append((key, v, y))
        rows.append(
            {
                "spectrum": key,
                "mid_utc": time.utc.isot,
                "bjd_tdb": t,
                "exposure_s": exp,
                "phase": p,
                "phase_error": phase_err(t),
                "m_kms": m,
                "opposite_kms": w,
                "opposite_plus50_kms": w + 50,
                "archive_kms": cat,
                "ha_kms": rv,
                "fit_se_kms": se,
                "window_min_kms": min(variations),
                "window_max_kms": max(variations),
                "observed_sigma_kms": sig,
                "peak_above_local": height / (base + slope * rv / 500),
                "pseudo_ew_A": ew,
                "fit_red_chi2": chi,
            }
        )
    result = pd.DataFrame(rows)
    print(result.round(3).to_string(index=False))
    result.to_csv("halpha.csv", index=False, float_format="%.10f")
    compare_spectra(spectra)


if __name__ == "__main__":
    main()
