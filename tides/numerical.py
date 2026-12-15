"""Numerical and independent small-distortion checks on the orbital predictions."""

import numpy as np
import pandas as pd

from passbands import ROOT, TSTAR, beaming, doppler, photons, planck, spectral_grid
from roche import Binary, project, shape


def leading(b):
    # Gomel et al. (2021), eqs 1–2. Zero gravity darkening and linear limb law.
    u = 0.4973
    q, s, x = b.mass / b.m, b.sini, b.radius / b.a
    a1 = 15 * u * 2 / (32 * (3 - u))
    a2 = 3 * (15 + u) / (20 * (3 - u))
    return np.array(
        [
            a1 * x**4 * q * (4 * s - 5 * s**3),
            -a2 * x**3 * q * s**2,
            -(5 / 3) * a1 * x**4 * q * s**3,
        ]
    )


def check():
    rows = []

    def record(test, value, reference, tolerance):
        err = value - reference
        print(
            f"{test:38} {value:13.6g} (difference {err:+.5g}, tolerance {tolerance:.3g})"
        )
        rows.append(
            {
                "test": test,
                "value": value,
                "reference": reference,
                "error": err,
                "tolerance": tolerance,
            }
        )
        assert abs(err) < tolerance

    b = Binary()
    ph = shape(b, 64, sphere=True)
    ref = (1 - np.sqrt(1 - ph["r"] ** 2)) / 2
    record(
        "intercepted_luminosity_fraction",
        ph["area"] @ ph["irr"] * ph["r"] ** 2,
        ref,
        1.0e-6,
    )
    flux, _, _ = project(b, ph, "TESS", m=96, mode="linear")
    record("sphere_max_harmonic_ppm", abs(flux[1:]).max() * 1.0e6, 0.0, 0.01)
    for second in [False, True]:
        s = shape(b, 48, second)
        temp = b.tempwd if second else b.temperature
        record(
            "L_bol_relative_" + ("WD" if second else "M"),
            s["area"] @ ((s["temp"] / temp) ** 4),
            1.0,
            1.0e-10,
        )
    # Far inside the Roche lobe, the leading series predicts C1, C2 and C3.
    weak = Binary(radius=0.07, exponent=0.0, temperature=3200.0)
    distorted = shape(weak, 64)
    coeff, _, _ = project(weak, distorted, "TESS", m=80, mode="linear")
    for j, c in enumerate(coeff[1:4] / leading(weak), 1):
        record(f"weak_tide_to_series_C{j}", c, 1.0, 0.01)

    w, grid = spectral_grid()
    model = grid[3200, 5.0]["flux"]
    record(
        "bolometric_PHOENIX_to_Stefan",
        2 * np.pi * np.trapezoid(model, w) * 1.0e-7 / (5.670374419e-5 * 3200**4),
        1.0,
        0.05,
    )
    for band in ["TESS", "W2"]:
        # For a Planck curve an infinitesimal boost is a temperature change.
        x = 1.43877688e7 / (w * TSTAR)
        p = planck(w, TSTAR)
        exact = photons(band, w, p * x / (-np.expm1(-x))) / photons(band, w, p)
        record(band + "_blackbody_beaming", doppler(band, w, p), exact, 1.0e-3)
        beam = beaming(band)
        record(
            band + "_limit_half_speed",
            doppler(band, w, model, vel=62.94),
            beam["b_phoenix"],
            0.01,
        )
        area = shape(b, 48)
        front = project(b, area, band, m=48)[0]
        face = project(Binary(i=0.0), area, band, m=48)[0]
        record(band + "_pole_on_ppm", 1.0e6 * np.max(abs(face[1:])), 0.0, 0.01)
        record(
            band + "_full_tide_C2_ppm",
            front[2] * 1.0e6,
            (-3414 if band == "TESS" else -2427) / (1 - beam["wd_frac"]),
            2.0,
        )
    pd.DataFrame(rows).to_csv(
        ROOT / "numerics.csv", index=False, float_format="%.11g", lineterminator="\n"
    )


if __name__ == "__main__":
    check()
