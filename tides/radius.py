"""Conditional radius diagnostics from the optical double wave and line width."""

from dataclasses import replace
from functools import cache

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from observe import save
from passbands import ROOT, K
from roche import OMEGA, RS, Binary, describe


@cache
def calc(b):
    return describe(b, n=28, m=32)


def main():
    nominal = Binary()
    K_old = (
        OMEGA
        * nominal.a
        * RS
        * nominal.mass
        / (nominal.mass + nominal.m)
        * nominal.sini
        / 1000
    )
    consistent = np.degrees(np.arcsin(nominal.sini * K / K_old))
    seasons = pd.read_csv(ROOT / "seasons.csv").query("variant=='standard'")
    cases = {
        "nominal": nominal,
        "low_mass": Binary(mass=0.747),
        "high_mass": Binary(mass=0.902),
        "low_exponent": Binary(exponent=0.05),
        "high_exponent": Binary(exponent=0.11),
        "new_K": Binary(i=consistent),
    }
    rows = []
    for case, b in cases.items():
        pred = calc(b)[0]
        for epoch in seasons.itertuples():

            def objective(r, bin0=b, tar=epoch.C2):
                return calc(replace(bin0, radius=r))[0]["C2"] - tar

            if case != "nominal" and epoch.season != "mean":
                continue
            r = brentq(objective, 0.26, 0.38, xtol=1.0e-6)
            new, w2 = calc(replace(b, radius=r))
            result = {
                "case": case,
                "season": epoch.season,
                "mass": b.mass,
                "incl": b.inclination,
                "exponent": b.exponent,
                "C2_R029": pred["C2"],
                "C2_measured": epoch.C2,
                "radius_from_C2": r,
                "vsini_from_C2": new["velocity"],
                "C3_from_C2": new["C3"],
                "W2_C2_from_TESS": w2["C2"],
                "T_at_same_L": 5772.0 * (0.008 / r**2) ** 0.25,
                "vsini_R029": pred["velocity"],
                "R_from_vsini": 0.29 * 27.9 / pred["velocity"],
                "R_from_vsini_err": 0.29 * 1.3 / pred["velocity"],
            }
            rows.append(result)
    df = pd.DataFrame(rows)
    print(df.round(4).to_string(index=False))
    save(df, "radius.csv")


if __name__ == "__main__":
    main()
