"""Transfer instantaneous fractional excesses between TESS and Gaia passbands.

Uses synthetic spectra and public instrument responses only. Run with NumPy 2 and
Requests. The saved table samples the fine calculation at coarser temperatures.
"""
import csv
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "scratch"
FILES = {
    "tess.csv": ("https://heasarc.gsfc.nasa.gov/docs/tess/data/tess-response-function-v2.0.csv",
                 "0751093d8e3384719ead1d1e82bc6423d97c52e602d80fa11176112d0b541928"),
    "dr4.zip": ("https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-passbands.zip",
                "952e94175c2f91ad736e9d91741399f381eec6b39df1cb81a4aaeed1fd4b97d4"),
    "edr3.zip": ("https://www.cosmos.esa.int/documents/29201/4226701/"
                 "GaiaEDR3_passbands_zeropoints.zip/b03ab6ac-8b02-9850-7586-7dd7cdbc84c9?t=1603980987171",
                 "d22a1d765a2e3e6815a9cb7e9bf0cf999c4bd1473148c0b031e57e6aac0e3b8f"),
}
H, C, K = 6.62607015e-34, 299792458., 1.380649e-23
TEMPS = np.arange(2500, 25001, 25)
STARS, FLARES = TEMPS[TEMPS <= 7000], TEMPS[TEMPS >= 5000]


def fetch(name):
    CACHE.mkdir(exist_ok=True)
    path = CACHE / name
    url, expected = FILES[name]
    if path.exists():
        body = path.read_bytes()
    else:
        response = requests.get(url, timeout=(15, 60))
        response.raise_for_status()
        body = response.content
    if hashlib.sha256(body).hexdigest() != expected:
        raise ValueError(f"Check the instrument response version for {name}")
    if not path.exists():
        path.write_bytes(body)
    return body


def filters():
    rows = [s for s in fetch("tess.csv").decode("ascii").splitlines() if s.strip()]
    bands = {"tess": np.loadtxt(rows, delimiter=",")}
    for label, file, member in [
        ("dr4", "dr4.zip", "ExtPhotSystemDR4_v3.5.txt"),
        ("interim", "dr4.zip", "ExtPhotSystemDR4_v3.4.txt"),
        ("edr3", "edr3.zip", "passband.dat"),
    ]:
        with ZipFile(io.BytesIO(fetch(file))) as archive:
            path, = [s for s in archive.namelist() if s.endswith("/" + member)]
            a = np.loadtxt(io.BytesIO(archive.read(path)))
        # Wavelength, G, error, BP, error, RP, error. 99.99 marks no response.
        for column, band in [(5, "rp"), (1, "g")]:
            t = a[:, column]
            bands[f"{label}_{band}"] = np.column_stack((a[:, 0], np.where(t == 99.99, 0., t)))
    for name, band in bands.items():
        nm, t = band.T
        assert np.all(np.diff(nm) > 0) and np.all((0 <= t) & (t <= 1))
        pivot = np.sqrt(np.trapezoid(t * nm, nm) / np.trapezoid(t / nm, nm))
        print(f"{name} pivot {pivot:.3f} nm")
        if name in ("dr4_rp", "dr4_g"):
            assert abs(pivot - {"dr4_rp": 779.13, "dr4_g": 621.37}[name]) < .05
    return bands


def counts(band):
    """Planck photon radiance integrated with throughput, per m², s and sr."""
    nm, throughput = band.T
    w = nm * 1e-9
    photons = (2 * C / w**4) / np.expm1((H * C / K) / (TEMPS[:, None] * w))
    return np.trapezoid(photons * throughput, w, axis=1)


def check_units(band, rates):
    """Cross-check six temperatures in frequency units on a 16x finer grid."""
    nm, throughput = band.T
    fine = np.linspace(nm[-1], nm[0], (len(nm) - 1) * 16 + 1)
    nu = C / (fine * 1e-9)
    temp = np.array([2500, 3500, 5000, 7000, 9000, 25000])
    b_nu = 2 * H * nu**3 / C**2 / np.expm1(H * nu / K / temp[:, None])
    test = np.trapezoid(np.interp(fine, nm, throughput) * b_nu / (H * nu), nu, axis=1)
    assert np.max(abs(test / rates[np.searchsorted(TEMPS, temp)] - 1)) < 6e-6


def contrasts(q):
    return q[-len(FLARES):][None, :] / q[:len(STARS), None]


def line(bands, rates, name, nm):
    """An unresolved additive line of equal incident photon flux in both filters."""
    ratio = np.interp(nm, *bands["tess"].T) / np.interp(nm, *bands[name].T)
    return ratio * (rates[name] / rates["tess"])[:len(STARS), None]


def main():
    bands = filters()
    rates = {name: counts(band) for name, band in bands.items()}
    tess = contrasts(rates["tess"])
    out = {}
    hot = STARS[:, None] < FLARES
    for name in bands:
        check_units(bands[name], rates[name])
        if name == "tess":
            continue
        gaia = contrasts(rates[name])
        out[name + "_add"] = tess / gaia
        out[name + "_patch"] = np.divide(tess - 1, gaia - 1, where=hot,
                                        out=np.full_like(tess, np.nan))
        same = STARS[:, None] == FLARES
        assert np.allclose(out[name + "_add"][same], 1.)
        if name.endswith("_rp"):
            # The ratio of two linear interpolants has extrema at interval ends.
            nm = np.union1d(bands[name][:, 0], bands["tess"][:, 0])
            nm = nm[(nm >= 620) & (nm <= 1000)]
            ha = line(bands, rates, name, 656.28)
            print(f"{name} H-alpha {ha.min():.6f} to {ha.max():.6f}, "
                  f"620-1000 nm minimum {line(bands, rates, name, nm).min():.6f}")
    assert line(bands, rates, "dr4_g", 486.13).max() == 0.
    for key, a in out.items():
        i, j = np.unravel_index(np.nanargmin(a), a.shape)
        print(f"{key} min {a[i, j]:.7f} at {STARS[i]} K + {FLARES[j]} K, "
              f"max {np.nanmax(a):.7f}")
    with (ROOT / "colours.csv").open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["star_K", "flare_K", *out])
        for i in np.flatnonzero(STARS % 500 == 0):
            for j in np.flatnonzero(FLARES % 1000 == 0):
                writer.writerow([STARS[i], FLARES[j],
                                 *(f"{a[i, j]:.7f}" if np.isfinite(a[i, j]) else ""
                                   for a in out.values())])


if __name__ == "__main__":
    main()
