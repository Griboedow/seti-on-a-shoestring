"""Numerical checks using independent quadrature, synthetic scans and LP witnesses."""

import json
from dataclasses import replace
from itertools import product

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.integrate import quad

from geometry import gain
from grains import planck_mean
from limits import Checker
from mixtures import data, grid, optimize, refs
from observations import angle, fit, scans
from sources import DIST, F0, PC, ROOT, SCR, SIG, ratios, response, secondary
from thermal import AREF, C, H, K, mean_power, model


def radiance():
    temps = np.array([180.0, 710.0, 1068.646, 1800.0, 5000.0, 1.0e5])
    bb = model()
    tab = bb.evaluate(temps)
    errors = []
    with fits.open(SCR / "vega.fits", memmap=False) as ff:
        s = ff[1].data
        for j in range(5):
            w, q = response(j)
            norm = np.trapezoid(
                np.interp(w * 1.0e10, s["WAVELENGTH"], s["FLUX"]) * 1.0e7 * q, w
            )
            np.testing.assert_allclose(norm, F0[j], rtol=1.0e-10)
            # Integrate via B_nu, changing the units to per wavelength.
            nu = C / w
            B = 2 * H * nu**3 / C**2 / np.expm1(H * nu[None, :] / K / temps[:, None])
            expected = (
                np.trapezoid(B * q * C / w**2, w, axis=1) * AREF / (DIST * PC) ** 2
            )
            errors.append(np.max(abs(expected / tab[:, j] - 1.0)))
    assert max(errors) < 1.0e-11
    rc = quad(lambda u: u**3 / np.expm1(u), 0.0, 100.0, epsabs=1.0e-13, epsrel=1.0e-12)[
        0
    ]
    sigma = 2 * np.pi * K**4 / (H**3 * C**2) * rc
    np.testing.assert_allclose(SIG, sigma, rtol=1.0e-10)
    np.testing.assert_allclose(
        bb.at(bb.xmin / temps), tab * np.expm1(bb.xmin / temps)[:, None], rtol=1.0e-11
    )
    assert np.all(np.diff([planck_mean(float(t), 2.0, 1.0) for t in temps]) > 0)
    return {
        "max_relative_error": max(errors),
        "sigma_relative_error": abs(sigma / SIG - 1.0),
    }


def synthetic():
    # Build the fluxes directly, without using the LP's column builder.
    obs = data()
    B = model()
    T = np.array([160.0, 400.0, 666.0, 1081.0, 1350.0])
    f = B.evaluate(T)
    b = np.array([14.0, 0.0, 0.9, 0.2, 0.0])
    z = np.array([0.0, 6.0, 0.3, 0.0, 0.03])
    change = b @ f
    total = obs.m[:4] * 349.0 + ((b + z) @ f)[[0, 2, 3, 4]] + obs.wd[:4]
    expected = np.r_[total, change[2:]]
    trial = replace(obs, expected=expected)
    good = optimize(trial, T, f)[0]["distance"]
    assert good < 1.0e-6
    restricted = optimize(trial, *grid(low=100.0, high=550.0, count=501))[0]["distance"]
    cap = B.colour(550.0)
    analytic = (change[2] - cap * change[3]) / (obs.sig[4] + cap * obs.sig[5])
    assert analytic > 0.0 and restricted + 1.0e-6 > analytic
    d = scans().query("run=='four' and subset=='common' and band>=2")
    for j, g in d.groupby("band"):
        y = total[j - 1] + change[j] * np.cos(angle(g.bjd))
        pars = fit(g, y=y)[0]
        np.testing.assert_allclose(pars, [total[j - 1], change[j], 0.0], atol=1.0e-9)
        # Exhaustively check the occultation bound on all 4096 binary masks.
        masks = np.asarray(list(product([0.0, 1.0], repeat=len(g))))
        psi = angle(g.bjd)
        X = np.array([np.ones(len(g)), np.cos(psi), np.sin(psi)]).T
        maps = np.linalg.lstsq(
            X / g.err.to_numpy()[:, None],
            -masks.T / g.err.to_numpy()[:, None],
            rcond=None,
        )[0]
        np.testing.assert_allclose(maps[1].max(), gain(g), rtol=1.0e-12)
    return {
        "positive_mixture_distance": good,
        "restricted_distance": restricted,
        "restricted_lower_bound": analytic,
        "extremal_masks_per_band": len(masks),
    }


def certificates():
    chk = Checker()
    d = pd.concat(
        [pd.read_csv(ROOT / f) for f in ["bounds.csv", "trough_bounds.csv"]]
    ).set_index("case")
    weights = d[["w0", "w1", "w2", "w3", "w4"]]
    for label, row in d.iterrows():
        w = weights.loc[label].to_numpy()
        chk.verify(label, w, row.kind, row.t_min, row.t_max)
    c = np.array([ratios(r) for _, r in refs().iloc[:35].iterrows()])
    assert np.max(c @ weights.loc["any_control"]) <= 0.0
    dist = pd.read_csv(ROOT / "distances.csv")
    assert np.all(
        (dist.constructive >= dist.lower) & (dist.constructive - dist.lower < 0.001)
    )
    for _, r in dist.iterrows():
        obs = data(tuple(map(int, r["case"].split("_")[-1])))
        w = r[obs.labels].to_numpy(float)
        np.testing.assert_allclose(w @ obs.y, r.lower, atol=1.0e-8)
        assert abs(w) @ obs.sig <= 1.0000001 and w @ obs.m <= 0.0
        for term, q in zip(["variable", "stationary"], obs.fold(w), strict=True):
            np.testing.assert_allclose(
                weights.loc[r["case"] + "_" + term], q, atol=1.0e-10
            )
    minima = pd.read_csv(ROOT / "minima.csv")
    pieces = pd.read_csv(ROOT / "minimizers.csv")
    assert np.all((minima.relative_gap >= 0.0) & (minima.relative_gap < 0.0005))
    for _, r in minima.iterrows():
        obj, bands = r["case"].split("_")
        bands = np.array(list(map(int, bands)))
        obs = data(tuple(bands))
        a = obs.y[-len(bands) :]
        np.testing.assert_allclose(
            weights.loc[r["case"]].to_numpy()[bands] @ a, r.lower, rtol=1.0e-9
        )
        z = pieces[pieces["case"] == r["case"]]
        T = z.temp.to_numpy()
        coeff = z.area_m2.to_numpy() / AREF
        pred = coeff @ model().evaluate(T)
        cost = {"area": coeff.sum(), "power": coeff @ mean_power(T), "W1": pred[1]}[obj]
        np.testing.assert_allclose(pred[bands], a, atol=1.0e-6)
        np.testing.assert_allclose(cost, r.constructive, rtol=1.0e-8)
    return {
        "cases": len(d),
        "enclosed_intervals": int(d.intervals.sum()),
        "distance_gap_max": (dist.constructive - dist.lower).max(),
        "minima_relative_gap_max": minima.relative_gap.max(),
    }


def examples():
    # Rebuild the three-band, finite-temperature solution from the public
    # table and its rounded parameters, independent of the optimizer.
    d = pd.read_csv(ROOT / "examples.csv").query(
        "bands==234 and case=='primary' and box==1.3"
    )
    obs = data()
    red = d.query("component=='red'").Ks_mJy.item()
    v = np.zeros(5)
    stat = np.zeros(5)
    for r in d.itertuples():
        if r.component == "red":
            continue
        term = v if r.component == "variable" else stat
        term += model().spectrum(r.temp) * r.area_m2 / AREF
    y = obs.m * red + obs.wd + np.r_[(v + stat)[[0, 2, 3, 4]], v[2:]]
    top = np.max(abs((y - obs.expected) / obs.sig))
    np.testing.assert_allclose(top, 1.3, rtol=1.0e-8)
    controls = pd.read_csv(ROOT / "two_zones.csv").iloc[:35]
    assert len(controls) == 35
    for r in pd.read_csv(ROOT / "grains.csv").itertuples():
        s = model(knee=r.lambda0_um, beta=r.beta)
        v = s.spectrum(r.T_variable_K) * r.variable_m2 / AREF
        z = s.spectrum(r.T_stationary_K) * r.stationary_m2 / AREF
        star = ratios(refs().loc["median_bp_rp"]) * r.red_Ks_mJy + secondary()[-1]
        np.testing.assert_allclose((v + z + star)[2:], obs.expected[1:4], rtol=1.0e-9)
        np.testing.assert_allclose(v[2:4], obs.expected[4:6], rtol=1.0e-9)
    return {"rebuilt_box": top, "simple_controls": int(controls.simple.sum())}


if __name__ == "__main__":
    report = {f.__name__: f() for f in [radiance, synthetic, certificates, examples]}
    (ROOT / "checks.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(report, indent=2))
