"""Illustrative grey-screen energetics and timing, independent of the light curves."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import Wien, astronomical_unit, c, h, k, sigma

ROOT = Path(__file__).resolve().parent
GM = 0.8 * 1.3271244e20  # SI, IAU nominal solar mass parameter
R = 2 * 6.957e8
TS = 4000.0
DIP = 0.10
CADAY = 86400.0


def ratio(wavelength_um, temperature):
    x = h * c / (wavelength_um * 1e-6 * k)
    return np.expm1(x / TS) / np.expm1(x / temperature)


def model(period_day, faces):
    r = (GM * (period_day * CADAY / (2 * np.pi)) ** 2) ** (1 / 3)
    t = TS * np.sqrt(R / r) / faces**0.25
    out = {
        "period_day": period_day,
        "faces": faces,
        "r_au": r / astronomical_unit,
        "r_over_star": r / R,
        "abs_bol_frac": DIP * (R / (2 * r)) ** 2,
        "T_view_K": t,
        "peak_lambda_um": 1e6 * Wien / t,
        "limb_lag_s": r * (1 - np.sqrt(1 - (R / r) ** 2)) / c,
        "far_side_lag_s": 2 * r / c,
        "t_cross_h": period_day * 24 / np.pi * np.arcsin(R / r),
        "tau_1e3_s": 1e3 / (4 * faces * sigma * t**3),
        "tau_1e6_s": 1e6 / (4 * faces * sigma * t**3),
    }
    for um in (3.6, 4.5):
        suffix = str(round(um * 10))
        b = ratio(um, t)
        out["gross_frac_" + suffix] = DIP * b
        out["net_frac_" + suffix] = DIP * (b - 1)
        out["area_gain_zero_" + suffix] = 1 / b
        out["area_gain_plus2pct_" + suffix] = (1 + 0.02 / DIP) / b
    return out


if __name__ == "__main__":
    result = pd.DataFrame(model(p, n) for p in (3, 5, 8) for n in (2, 1))
    print(result.round(5).to_string(index=False))
    result.to_csv(
        ROOT / "geometry.csv", index=False, float_format="%.8g", lineterminator="\n"
    )
