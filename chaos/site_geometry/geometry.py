"""Offline geometry, explicit propagation models and a separate intensity audit."""

import csv
import json
from itertools import product
from math import ceil, cos, exp, expm1, pi, radians, sin, sqrt
from pathlib import Path

import erfa
import numpy as np
from scipy.integrate import quad
from scipy.special import j1, jn_zeros

HERE = Path(__file__).resolve().parent
C = 299792458.0
AU = 149597870700.0
PC = AU * 648000 / pi
DAY = 86400.0
EARTH = 12742000.0
FIRST = float(jn_zeros(1, 1)[0]) / pi
# ITRF metres. See README for the individual sources and reference point caveats.
PARKES = (-4554231.6, 2816759.1, -3454036.1)
FAST = (-1668557.207, 5506838.527, 2744934.966)
NRT = (4324165.81, 165927.11, 4670132.83)
WSRT = (3828445.659, 445223.6, 5064921.5677)
SCAN = 1071.251456
PSR = dict(first=PARKES, second=FAST, ra=(9, 53, 9.3), dec=(7, 55, 35.7),
           mjd=58751 + (7410 + SCAN / 2) / DAY, half=SCAN / 2 + 20, site_pad=500)
B2 = dict(first=NRT, second=WSRT, ra=(23, 9, 4.8988), dec=(48, 42, 23.91),
          mjd=59884.83394049601, half=2, site_pad=3500)


def angle(hms):
    h, m, s = hms
    return radians(h + m / 60 + s / 3600)


def projection(first, second, ra, dec, mjd, half, site_pad):
    """Rotate a J2000 direction to Earth axes, no clock fit or IERS downloads."""
    b = np.subtract(second, first)
    chord = float(np.linalg.norm(b))
    a, d = 15 * angle(ra), angle(dec)
    n = np.array([cos(a) * cos(d), sin(a) * cos(d), sin(d)])
    nh = ceil(half)
    t = mjd + np.linspace(-half, half, 2 * nh + 1) / DAY
    # TAI-UTC = 37 s in 2019 and 2022. Use UT1 ≈ UTC and omit polar motion.
    r = erfa.c2t06a(2400000.5, t + 69.184 / DAY, 2400000.5, t, 0., 0.)
    sky = r @ n
    transverse = np.linalg.norm(np.cross(sky, b), axis=1)
    # Triangle bound for offsets and rotations, including half a grid step.
    pad = site_pad + chord * (radians(30 / 3600) + 1.5 * 7.30e-5)
    upper = chord + site_pad
    return dict(mjd_center=mjd, chord_m=chord, chord_limit_m=upper,
                projected_m=float(transverse[nh]), sampled_m=[transverse.min(), transverse.max()],
                envelope_m=[max(0., transverse.min() - pad), min(upper, transverse.max() + pad)],
                plane_wave_abs_delay_ms=abs(float(sky[nh] @ b)) / C * 1000,
                max_chord_delay_ms=upper / C * 1000)


def loss(ratio):
    """1 minus Airy power at a separation of ratio times lambda / diameter."""
    x = pi * ratio
    if abs(x) < 1e-3:
        return x*x * (1/4 - 5*x*x/192)
    return 1 - (2 * j1(x) / x)**2


def steering(g, dl_pc, z, center_mhz, edges, fractional, unit):
    # D_M is the observer-area distance at the source. D_A = D_M / (1+z).
    dm = dl_pc * PC / (1 + z)
    b = g["projected_m"]
    separation = b / dm
    size = C / (center_mhz * 1e6 * (1 + z) * separation)
    lo, hi = g["envelope_m"]
    grid = [size * f * b / bp * center_mhz / mhz for f, bp, mhz in
            product((1 - fractional, 1 + fractional), (lo, hi), edges)]
    return dict(departure_rad=separation, chord_max_rad=g["chord_limit_m"] / (dm * (1-fractional)),
                scale_m=size, first_null_in_unit=FIRST * size / unit,
                first_null_range_in_unit=[FIRST * min(grid) / unit, FIRST * max(grid) / unit],
                loss={name: loss(d / size) for name, d in
                      [("km", 1000.), ("earth", EARTH), ("au", AU)]},
                max_earth_loss_in_grid=loss(EARTH / min(grid)))


def phase_variance(b, pc, khz=300., nu=1271.):
    """Angularly weighted ray-phase variance for a Galactic circular image."""
    tau = 1 / (2 * pi * khz * 1e3)
    return (2 * pi * b * nu * 1e6 / C)**2 * C * tau / (pc * PC)


def band(a, span):
    """Flat equal rectangular bands. span is width divided by decorrelation bandwidth."""
    if span == 0:
        var, diff = 1., -expm1(-a)
    else:
        def integrate(difference):
            def integrand(u):
                q = 1 / (1 + u*u)
                factor = -expm1(-a*q) if difference else 1.
                return (2 / span) * (1 - u / span) * q * factor
            return quad(integrand, 0., span, epsabs=1e-14, epsrel=1e-11)[0]
        var, diff = integrate(False), integrate(True)
    return dict(intensity_corr=1 - diff / var, fractional_site_rms=sqrt(var),
                fractional_difference_rms=sqrt(2 * diff))


def scintillation(g):
    b = g["projected_m"]
    out = {}
    for d in (300, 1300, 2900, 10):
        a = phase_variance(b, d)
        grid = [phase_variance(bp, d, khz) for bp, khz in
                product(g["envelope_m"], (270, 330))]
        out[str(d)] = dict(
            ray_phase_rms_rad=sqrt(a), field_coherence=exp(-a / 2),
            intensity_corr_grid=[exp(-max(grid)), exp(-min(grid))],
            intensity_corr_axial_ratio_3=[exp(-1.8 * a), exp(-0.2 * a)],
            baseline_for_exp_minus_one_km=b / sqrt(a) / 1000,
            band_mhz={str(w): band(a, w / .3) for w in (0, 4, 92)})
    return out


def fresnel(pc, mhz, source_pc=262.):
    """Observer-plane Fresnel length for a screen at pc from Earth."""
    return sqrt(C / (mhz * 1e6) * pc * PC / (2 * pi * (1 - pc / source_pc)))


def weak(g):
    b = g["projected_m"]
    result = {}
    for pc in (4.4, 16.4, 26., 170.):
        # q is rms phase difference over one observer-plane Fresnel scale at 324 MHz.
        rf = fresnel(pc, 324.)
        rows = []
        for alpha, q in product((1., 5/3), (.1, .3)):
            rms = q * (324 / 1369) * (b / rf)**(alpha/2)
            rows.append(dict(alpha=alpha, q_rad=q, phase_rms_rad=rms,
                             first_order_difference_ceiling=2 * rms))
        result[str(pc)] = dict(fresnel_km_1369=fresnel(pc, 1369.) / 1000, scenarios=rows)
    return result


def read(folder, file):
    with (HERE.parent / folder / file).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def burst(file):
    return read("two_sites", file + ".csv")


def fit(u, v):
    slope = max(0., float(u @ v / (u @ u)))
    return slope, np.linalg.norm(v - slope * u) / np.linalg.norm(v)


def copies(sims, eligible):
    """Reconstruct the ten gain-one copies using the released profile reductions."""
    root = HERE.parent / "two_sites"
    with np.load(root / "nrt.npz") as data:
        x = data["low"][1312:2312]
    with np.load(root / "profiles.npz") as data:
        wb = data["wb"]
    h = np.array([1., -1., -1., 1.])
    u = (x.reshape(-1, 4) @ h)[eligible]
    out = []
    for r in sims:
        start = int(r["start"])
        noise = wb[start:start + 16000].reshape(-1, 16).mean(axis=1)
        v = ((float(r["slope"]) * x + noise).reshape(-1, 4) @ h)[eligible]
        out.append(fit(u, v)[1])
    return out


def measured():
    """Summarize only the existing intensity decisions and the copy replay."""
    p = {}
    for r in read("paired_pulses", "single.csv"):
        n = int(r["pulses"])
        p[r["section"]] = dict(median=[n - int(r["disagree"]), n])
    for r in read("paired_pulses", "scores.csv"):
        if r["method"] == "maximum":
            p[r["section"]]["brightest"] = [int(r["same"]), int(r["n"])]
    rows = [r for r in burst("corrected_slots") if r["band"] == "low"
            and r["statistic"] == "curvature" and r["eligible"] == "True"]
    fits = {}
    for shift in (0, -16, 16, -40000):
        u, v = np.array([[float(r["nrt"]), float(r["wb"])] for r in rows
                         if int(r["shift_us"]) == shift]).T
        g, residual = fit(u, v)
        ok = (u < 0) == (v < 0)
        strong = abs(u) >= 5
        fits[str(shift)] = dict(same=[int(ok.sum()), len(u)],
                                nrt_strong=[int(ok[strong].sum()), int(strong.sum())],
                                slope=g, relative_residual=residual)
    sims = [r for r in burst("replays") if r["gain"] == "1"]
    eligible = [int(r["slot"]) for r in rows if r["shift_us"] == "0"]
    anchor, = [r for r in burst("corrected_registration") if r["chosen"] == "True"]
    return dict(parkes_fast=p, nrt_wb=fits, fitted_peak_rho=float(anchor["rho"]),
                copy_residuals=copies(sims, eligible),
                gain_replay=[sum(int(r[k]) for r in sims) for k in ("same", "n")])


def calculate():
    p, f = projection(**PSR), projection(**B2)
    return dict(parkes_fast=p, nrt_wb=f,
                pulsar_steering_au=steering(p, 262, 0., 1369., (1241,1497), 5/262, AU),
                burst_steering_pc=steering(f, 362.4e6, .0771, 1271., (1240,1332), .05, PC),
                burst_screen_pc=scintillation(f), pulsar_screen_pc=weak(p),
                intensity_diagnostics=measured())


def rounded(x):
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, list):
        return [rounded(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(f"{x:.10g}")
    return x


if __name__ == "__main__":
    print(json.dumps(rounded(calculate()), indent=2, allow_nan=False))
