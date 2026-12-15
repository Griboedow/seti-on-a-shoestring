"""Three illustrative emissivities and grey grains. No mineral fit or phase fit."""

from functools import cache

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import brentq

from mixtures import data, grid, optimize, refs
from sources import AU, INEP, SIG, geometric, ratios, save, secondary
from thermal import AREF, PREF, C, H, K, mean_power, model


@cache
def planck_mean(t, knee, beta):
    if beta == 0:
        return 1.0
    turn = H * C / (K * t * knee * 1.0e-6)

    def density(u):
        return u**3 / np.expm1(u) * min(1.0, (u / turn) ** beta)

    return (
        15.0
        / np.pi**4
        * quad(
            density,
            0.0,
            100.0,
            points=[turn] if turn < 100 else [],
            epsabs=1.0e-12,
            epsrel=1.0e-11,
        )[0]
    )


def spatial(temp, knee, beta):
    # Spherical, isolated, unshielded grains. Return two conservative
    # distance bounds and an illustrative azimuth-averaged heating radius.
    b = geometric()
    lr = b["red_lum"] * planck_mean(3220.0, knee, beta)
    lw = b["wd_lum"] * planck_mean(b["wd_temp"], knee, beta)
    ar, aw = b["am_au"], b["aw_au"]
    target = 16.0 * np.pi * SIG * AU**2 * temp**4 * planck_mean(temp, knee, beta)

    def lower(r):
        return lr / (r + ar) ** 2 + lw / (r + aw) ** 2 - target

    def upper(r):
        return (
            max(lr / (r - s * ar) ** 2 + lw / (r + s * aw) ** 2 for s in [-1, 1])
            - target
        )

    # <1 / (r^2 + a^2 - 2ra cos phi)> = 1 / (r^2 - a^2) at r>a.
    def average(r):
        return lr / (r * r - ar * ar) + lw / (r * r - aw * aw) - target

    return (
        0.0 if lower(0.0) <= 0 else brentq(lower, 0.0, 1.0e4),
        brentq(average, ar + 1.0e-8, 1.0e4),
        brentq(upper, ar + 1.0e-8, 1.0e4),
    )


def solution(knee, beta):
    obs = data()
    x = obs.y[1:4].copy()
    a = obs.y[-3:]
    mstar = ratios(refs().loc["median_bp_rp"])
    bb = model(knee=knee, beta=beta)
    t = bb.temp(a[0] / a[1])
    v = bb.spectrum(t)
    b = a[1] / v[3]
    change = v * b
    x -= change[2:]

    # A conditional example. Fit W2 and W3 modulation, then solve for
    # a red dwarf and one stationary temperature using the three means.
    def steady(temp):
        f = bb.spectrum(temp)
        A = np.stack([mstar[2:], f[2:]], axis=-1)
        red, z = np.linalg.solve(A[:2], x[:2])
        return (red * mstar[4] + z * f[4] - x[2], red, z, f)

    out = {
        "lambda0_um": knee,
        "beta": beta,
        "T_variable_K": t,
        "variable_m2": b * AREF,
        "C4_mJy": change[4],
        "C1_mJy": change[1],
        "stationary_solution": False,
    }
    for l, r in zip(["inner", "average", "outer"], spatial(t, knee, beta), strict=True):
        out["r_variable_" + l + "_au"] = r
    p = mean_power(t) * b * PREF * planck_mean(t, knee, beta)
    out["variable_power_pct"] = 100.0 * p / geometric()["lum"]
    r = out["r_variable_average_au"]
    out["Kepler_period_d"] = (
        INEP.period * (r / geometric()["sep_au"]) ** 1.5
        if r >= geometric()["edge_au"]
        else np.nan
    )
    for use in [(2, 3), (2, 3, 4)]:
        mesh = grid(low=100.0, high=1800.0, knee=knee, beta=beta, count=1201)
        best, _, _ = optimize(data(use), *mesh, max_Ks=0.03)
        out["distance_" + "".join(map(str, use))] = best["distance"]
    T = np.geomspace(100.0, 1800.0, 1201)
    f = bb.evaluate(T)[:, 2:]
    # The determinant vanishes whenever the two colour columns span x.
    det = f @ np.cross(mstar[2:], x)
    candidates = []
    for j in np.flatnonzero(det[1:] * det[:-1] <= 0.0):
        root = brentq(
            lambda temp: bb.spectrum(temp)[2:] @ np.cross(mstar[2:], x), T[j], T[j + 1]
        )
        res, red, z, s = steady(root)
        if red <= 0 or z <= 0 or abs(res) > 1.0e-5:
            continue
        candidates.append((root, red, z, s))
    out["positive_roots"] = len(candidates)
    if not candidates:
        return out
    assert len(candidates) == 1
    tc, red, z, s = candidates[0]
    mean = red * mstar + secondary()[-1] + change + z * s
    np.testing.assert_allclose(mean[2:], obs.expected[1:4], atol=1.0e-7)
    np.testing.assert_allclose(change[2:4], obs.expected[4:6], atol=1.0e-7)
    L = p + mean_power(tc) * z * PREF * planck_mean(tc, knee, beta)
    out.update(
        stationary_solution=True,
        T_stationary_K=tc,
        stationary_m2=z * AREF,
        red_Ks_mJy=red,
        combined_Ks_mJy=mean[0],
        Ks_shift_se=(mean[0] - obs.expected[0]) / obs.sig[0],
        power_pct=100.0 * L / geometric()["lum"],
    )
    for l, r in zip(
        ["inner", "average", "outer"], spatial(tc, knee, beta), strict=True
    ):
        out["r_stationary_" + l + "_au"] = r
    return out


if __name__ == "__main__":
    df = pd.DataFrame(
        [
            solution(*params)
            for params in [(10.0, 0.0), (10.0, 1.0), (2.0, 1.0), (2.0, 2.0)]
        ]
    )
    save(df, "grains.csv")
    print(df.T.to_string())
