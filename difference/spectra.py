"""Vega-calibrated WISE changes for a grey emitter of fixed temperature.

Run python radiance/sources.py once to populate the shared calibration cache,
then python difference/spectra.py from the repository root. Temperatures are K.
Columns r12, r32 and r42 divide signed W1, W3 and W4 changes by the W2 change.
Projected area, emissivity and distance cancel. Use the nominal W4 response
and apply no additional monochromatic colour correction.
"""
import hashlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
CAL = ROOT.parent / "radiance"
sys.path.insert(0, str(CAL))
from sources import F0, SCR
from thermal import C, H, K, model


def ratios(flux):
    return flux[:, [0, 2, 3]] / flux[:, 1, None]


def run():
    temp = np.r_[np.arange(250, 1501, 25), 3500, 4500, 6000]
    zero = np.array([309540., 171787., 31674., 8363.])  # mJy
    np.testing.assert_array_equal(F0[1:], zero)
    manifest = pd.read_csv(CAL / "inputs.csv").set_index("name")
    for name in ["vega.fits", *(f"RSR-W{j}.txt" for j in range(1, 5))]:
        assert hashlib.sha256((SCR / name).read_bytes()).hexdigest() == manifest.at[name, "sha256"]
    result = ratios(model().evaluate(temp)[:, 1:])
    assert np.isfinite(result).all() and (result > 0).all()
    assert (np.diff(result, axis=0) * [1, -1, -1] > 0).all()

    # Cross-check the shared B_lambda integrator in F_nu. With photon response
    # R, counts are proportional to integral F_nu R d(lambda) / lambda.
    check = []
    with fits.open(SCR / "vega.fits", memmap=False) as ff:
        v = ff[1].data
        for j, scale in enumerate(zero, 1):
            wave, rsr = np.loadtxt(SCR / f"RSR-W{j}.txt", usecols=(0, 1)).T
            lam = wave * 1e-6
            nu = C / lam
            vega = np.interp(wave * 1e4, v["WAVELENGTH"], v["FLUX"]) * 1e7 * lam**2 / C
            planck = (2 * H * nu**3 / C**2) / np.expm1(H * nu / (K * temp[:, None]))
            norm = np.trapezoid(vega * rsr / lam, lam)
            check.append(scale * np.trapezoid(planck * rsr / lam, lam, axis=1) / norm)
    np.testing.assert_allclose(result, ratios(np.column_stack(check)), rtol=2e-12, atol=0)
    table = pd.DataFrame(result, columns=["r12", "r32", "r42"])
    table.insert(0, "T", temp)
    table.to_csv(ROOT / "spectra.csv", index=False, float_format="%.13g", lineterminator="\n")


if __name__ == "__main__":
    run()
