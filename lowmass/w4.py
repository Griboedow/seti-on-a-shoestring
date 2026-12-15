"""Check whether the illustrative continuum spectra contradict the known W4 point."""

import hashlib

import numpy as np
import pandas as pd
from astropy.io import fits

from continuum import mix
from forecast import ROOT, SCR, calibration, get, trend


def check():
    cal = calibration()
    p = ROOT.parent / "companion" / "data" / "RSR-W4.txt"
    if not p.exists():
        p = get(
            p.name,
            "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/RSR-W4.txt",
        )
    assert (
        hashlib.sha256(p.read_bytes()).hexdigest()
        == "4ca190e312c8eefba40f068e5443fe2e1a01389dfac03cc73ecf938aa38a7f8c"
    )
    w, r, _ = np.loadtxt(p).T
    v = ROOT.parent / "companion" / "data" / "alpha_lyr_stis_011.fits"
    if not v.exists():
        v = SCR / v.name
    vega = fits.getdata(v, 1)
    z = np.interp(
        w,
        vega["WAVELENGTH"] * 1.0e-4,
        vega["FLUX"] * vega["WAVELENGTH"] ** 2 / 2.99792458e18 * 1.0e26,
    )
    norm = np.trapezoid(z * r / w, w)
    star = trend(w, 3768.0, cal) / (4.65 - 1.0)
    out = []
    for f in pd.read_csv(ROOT / "continuum_fit.csv").itertuples():
        extra = sum(
            weight * trend(w, t, cal)
            for t, weight in mix(f.model, f.coefficient).items()
        )
        predicted = -2.5 * np.log10(np.trapezoid((star + extra) * r / w, w) / norm)
        out.append(
            {
                "model": f.model,
                "nominal_W4_mag": predicted,
                "observed_mag": 7.604,
                "formal_error_mag": 0.172,
            }
        )
    q = pd.DataFrame(out)
    q.to_csv(ROOT / "w4.csv", index=False, float_format="%.9g", lineterminator="\n")
    print(q.to_string(index=False))


if __name__ == "__main__":
    check()
