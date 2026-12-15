"""Exploratory limits on binary occultation and exposed passive heating."""

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from mixtures import data
from observations import angle, design, scans
from sources import AU, INEP, ROOT, RS, SIG, geometric, hot_distance, hottest, save
from thermal import AREF, model


def min_distance(T, faces):
    # Both distances to the stars are <= r + a_i. This is a conservative
    # lower bound on heating at every azimuth in the orbital plane.
    b = geometric()

    def f(r):
        power = (
            b["red_lum"] / (r + b["am_au"]) ** 2 + b["wd_lum"] / (r + b["aw_au"]) ** 2
        )
        return power / (4 * np.pi * SIG * AU**2 * faces) - T**4

    return brentq(f, 0.0, 1.0e4) if f(0.0) > 0 else 0.0


def location():
    b = geometric()
    edge = b["edge_au"]
    now = pd.read_csv(ROOT / "two_zones.csv").query("template=='median_bp_rp'").iloc[0]
    cold = pd.read_csv(ROOT / "cold.csv").iloc[0].upper_T
    temps = [("hot", now.hot_K), ("stationary", now.cold_K), ("cold_limit", cold)]
    out = []
    for tag, T in temps:
        for f in [4, 2, 1]:
            r0 = min_distance(T, f)
            r1 = hot_distance(T, f)
            out.append(
                {
                    "zone": tag,
                    "temperature_K": T,
                    "faces": f,
                    "min_radius_au": r0,
                    "max_radius_au": r1,
                    "min_edge_ratio": r0 / edge,
                    "max_edge_ratio": r1 / edge,
                    "min_kepler_d": INEP.period * (r0 / b["sep_au"]) ** 1.5
                    if r0 >= edge
                    else np.nan,
                    "max_kepler_d": INEP.period * (r1 / b["sep_au"]) ** 1.5
                    if r1 >= edge
                    else np.nan,
                }
            )
    df = pd.DataFrame(out)
    save(df, "radius.csv")
    print(df.round(6).to_string(index=False))
    print(
        "Point-mass period ratio and hours at edge",
        (edge / b["sep_au"]) ** 1.5,
        24 * INEP.period * (edge / b["sep_au"]) ** 1.5,
    )


def gain(g):
    # The coefficient at fixed phase is a linear form l @ y. For any
    # dimming 0 <= d_i <= D, its contribution -l @ d is <= gain * D.
    X = design(angle(g.bjd))
    W = X.T / g.err.to_numpy() ** 2
    ell = np.linalg.solve(W @ X, W)[1]
    G = -ell[ell < 0].sum()
    assert abs(ell.sum()) < 1.0e-12 and G > 0.0
    np.testing.assert_allclose(ell @ X, [0.0, 1.0, 0.0], atol=1.0e-12)
    return G


def occultation():
    bb = model()
    b = geometric()
    d = scans().query("run=='four' and subset=='common' and band>=2")
    edge = b["edge_au"]
    rows = []
    for radius in [0.29, 0.325]:
        area = np.pi * (radius**2 + b["wd_radius_solar"] ** 2) * RS**2
        inc = np.deg2rad(31.32)
        h = ((edge - b["am_au"]) * np.cos(inc) - radius * RS / AU) / np.sin(inc)
        print("Red dwarf R/Rsun, total area in m², minimum H/r", radius, area, h / edge)
        for j, g in d.groupby("band"):
            obs = data()
            observed = obs.y[obs.labels.index(f"C{j}")]
            G = gain(g)

            def flux(T, band=j, area_m2=area, coef=G):
                return bb.spectrum(T)[band] * area_m2 * coef / AREF

            temp = brentq(lambda T, target=observed: flux(T) - target, 100.0, 5000.0)
            for faces in [4, 2, 1]:
                cap = hottest(edge, faces)
                peak = flux(cap)
                rows.append(
                    {
                        "radius_solar": radius,
                        "stellar_area_m2": area,
                        "min_height_edge": h / edge,
                        "band": j,
                        "faces": faces,
                        "scan_gain": G,
                        "T_cap": cap,
                        "ceiling_mJy": peak,
                        "observed_mJy": observed,
                        "fraction": peak / observed,
                        "T_required": temp,
                    }
                )
    df = pd.DataFrame(rows)
    save(df, "occultation.csv")
    print(df.round(5).to_string(index=False))


if __name__ == "__main__":
    location()
    occultation()
