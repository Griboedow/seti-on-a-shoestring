"""Metadata-only sensitivity study of two frozen planet RV templates."""

from dataclasses import replace
from pathlib import Path

import astropy.units as u
import matplotlib
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq

from velocity import (
    DAY_S,
    GJ,
    K2,
    K2_ALT,
    TAU,
    C,
    H,
    K,
    eclipse_phase,
    mean_at_true,
    relative,
    true_anomaly,
)

iers.conf.auto_download = False
iers.conf.auto_max_age = None
DATA = Path(__file__).resolve().parents[1] / "doppler"
LASILLA = EarthLocation.from_geodetic(-70.7346 * u.deg, -29.2584 * u.deg, 2400 * u.m)
R = 115000
RES = C / R
SIGMA = RES / np.sqrt(8 * np.log(2))
# Published historical shapes are stress tests, not search templates.
L14 = replace(
    GJ, period=2.64389803, tc=2454865.084034, ecc=0.1616, omega=327.2, inc=86.858
)
IM26 = replace(
    GJ,
    period=2.6438904,
    tc=2454428.860,
    ecc=0.155,
    omega=np.degrees(-0.710),
    kstar=17.42,
)
NODES, WEIGHTS = np.polynomial.legendre.leggauss(11)
WEIGHTS = WEIGHTS / 2


def midpoint_bjd(rows, star):
    """Approximate exposure midpoints, without an exposure-meter correction."""
    t = Time(
        rows.t_min.to_numpy() + rows.t_exptime.to_numpy() / (2 * DAY_S),
        format="mjd",
        scale="utc",
        location=LASILLA,
    )
    sky = SkyCoord(star.ra * u.deg, star.dec * u.deg)
    return (
        t.tdb + t.light_travel_time(sky, kind="barycentric", ephemeris="builtin")
    ).jd


def exact_minimum(o, angle):
    """Mean anomaly at minimum projected separation near angle = pi/2 or 3pi/2."""
    sini2 = np.sin(np.deg2rad(o.inc)) ** 2

    def stationary(u):
        nu = u - o.w
        dr = o.ecc * np.sin(nu) / (1 + o.ecc * np.cos(nu))
        return dr * (1 - sini2 * np.sin(u) ** 2) - sini2 * np.sin(u) * np.cos(u)

    root = brentq(stationary, angle - 0.2, angle + 0.2)
    return mean_at_true(root - o.w, o.ecc)


def projected_z_km(o, t):
    """Relative planet z positive *toward* us."""
    v = true_anomaly(o, t)
    a_sini = o.krel * o.period * DAY_S * np.sqrt(1 - o.ecc**2) / TAU
    return a_sini * (1 - o.ecc**2) / (1 + o.ecc * np.cos(v)) * np.sin(o.w + v)


def delayed(o, t):
    """Illustrative differential source-to-observer photon delay relative to transit."""
    out = t
    z0 = projected_z_km(o, o.tc)
    for _ in range(3):
        out = t + (projected_z_km(o, out) - z0) / C / DAY_S
    return relative(o, out)


def options(o):
    """One-coordinate perturbations, not a reconstruction of a posterior."""
    for name, lo, hi in (
        [
            ("period", 1.2e-7, 1.2e-7),
            ("tc", 0.000041, 0.000041),
            ("inc", 0.04, 0.04),
            ("mstar", 0.009, 0.009),
        ]
        if o == GJ
        else [
            ("period", 0.000010, 0.000010),
            ("tc", 0.000068, 0.000067),
            ("inc", 0.0088, 0.0079),
            ("mstar", 0.02, 0.02),
        ]
    ):
        for suffix, delta in [("low", -lo), ("high", hi)]:
            yield f"{name}_{suffix}", replace(o, **{name: getattr(o, name) + delta})
    if o == GJ:
        # Preserve timing when moving in e. Solve on the observed negative-omega branch.
        for sign, label in [(-1, "low"), (1, "high")]:
            for key, delta_e, delta_phase in [
                ("e_fixed_phase", sign * 0.0027, 0),
                ("phase_fixed_e", 0, sign * 0.00010),
            ]:
                new = replace(o, ecc=o.ecc + delta_e)
                phase = eclipse_phase(o) + delta_phase
                w = brentq(
                    lambda w, new=new, phase=phase: (
                        eclipse_phase(replace(new, omega=w)) - phase
                    ),
                    290,
                    359,
                )
                yield f"{key}_{label}", replace(new, omega=w)
            yield "omega_only_" + label, replace(o, omega=o.omega + sign * 1.54)
        yield "Lanotte_2014", L14
        yield "Im_2026_RV_only", IM26
        yield "Turtelboom_2026_mass", replace(o, mstar=0.42)
    else:
        for name, h, k in [
            ("h_low", H - 0.24, K),
            ("h_high", H + 0.11, K),
            ("k_low", H, K - 0.25),
            ("k_high", H, K + 0.26),
        ]:
            yield (
                name,
                replace(o, ecc=h * h + k * k, omega=np.degrees(np.arctan2(k, h))),
            )
        yield "Sarkis_2018_shape", K2_ALT
        yield "Cloutier_2019_clock", replace(o, tc=2457264.39142, period=32.93962)
        yield "Cloutier_2019_mass", replace(o, mstar=0.495)
    yield "same_clock_circular", replace(o, ecc=0)


def fit_diagnostics(o, t):
    """Independent derivative check, secondary phase and time conventions."""
    v = relative(o, t)
    # Position derivative, taking care of loss of precision at full Julian dates.
    dt = 5 / DAY_S
    finite = -(projected_z_km(o, t + dt) - projected_z_km(o, t - dt)) / (
        (t + dt - (t - dt)) * DAY_S
    )
    derivative_error = np.max(abs(finite - v))
    assert derivative_error < 2e-5
    circ = replace(o, ecc=0)
    expected = circ.krel * np.sin(TAU * (t - o.tc) / o.period)
    assert np.max(abs(expected - relative(circ, t))) < 1e-8
    t0 = exact_minimum(o, np.pi / 2)
    t1 = exact_minimum(o, 3 * np.pi / 2)
    phase0 = mean_at_true(np.pi / 2 - o.w, o.ecc)
    dt_s = ((t0 - phase0 + np.pi) % TAU - np.pi) * o.period * DAY_S / TAU
    return {
        "Krel_kms": o.krel,
        "v_transit_kms": relative(o, o.tc),
        "e_cos_w": o.ecc * np.cos(o.w),
        "e_sin_w": o.ecc * np.sin(o.w),
        "phase_eclipse": eclipse_phase(o),
        "phase_projected": ((t1 - t0) / TAU) % 1,
        "projected_transit_delta_s": dt_s,
        "max_projected_convention_kms": np.max(abs(relative(o, t + dt_s / DAY_S) - v)),
        "max_light_time_kms": np.max(abs(delayed(o, t) - v)),
        "max_70s_clock_kms": np.max(abs(relative(o, t + 70 / DAY_S) - v)),
        "max_derivative_error_kms": derivative_error,
    }


def recovery(true_samples, template_center):
    """Peak of an equally weighted Gaussian stack, permitting a single bulk shift."""
    d = true_samples - template_center[:, None]

    # At zero the amplitude is the mean of the exposure-integrated Gaussian cores.
    def at(offset):
        kernel = np.exp(-0.5 * ((d - offset) / SIGMA) ** 2)
        return (kernel @ WEIGHTS).mean()

    grid = np.arange(np.floor(d.min() * 20), np.ceil(d.max() * 20) + 1) / 20
    peak = max(at(x) for x in grid)
    return at(0.0), max(at(0.0), peak)


def summarize_diff(d):
    return {
        "median_abs_kms": np.median(abs(d)),
        "p90_abs_kms": np.quantile(abs(d), 0.9),
        "max_abs_kms": np.max(abs(d)),
        "rms_kms": np.sqrt(np.mean(d * d)),
        "scatter_after_free_offset_kms": np.std(d),
        "n_gt_half_res": int(np.sum(abs(d) > RES / 2)),
        "n_gt_res": int(np.sum(abs(d) > RES)),
    }


def tracks(host, star, rows, o):
    t = midpoint_bjd(rows, star)
    dt = rows.t_exptime.to_numpy() / (2 * DAY_S)
    sub = t[:, None] + dt[:, None] * NODES
    samples = relative(o, sub)
    v = relative(o, t)
    begin, end = relative(o, t - dt), relative(o, t + dt)
    # Both benchmarks use the red-positive convention. The first is the
    # original catalog clock and K, the second keeps the new clock and mass.
    old = star.kp * np.sin(TAU * (t - star.pl_tranmid) / star.pl_orbper)
    circ = relative(replace(o, ecc=0), t)
    output = rows[["dp_id", "hostname", "split", "night", "t_exptime"]].copy()
    output["bjd_mid_tdb_approx"] = t
    output["phase"] = ((t - o.tc) / o.period) % 1
    output["primary_kms"] = v
    output["mean_kms"] = samples @ WEIGHTS
    output["exposure_span_kms"] = np.ptp(np.column_stack([begin, samples, end]), axis=1)
    output["catalog_circle_kms"] = old
    output["new_circle_kms"] = circ
    output["sarkis_kms"] = relative(K2_ALT, t) if o == K2 else np.nan
    summary, stress, stacking = [], [], []
    tests = [("catalog_circle", old), ("new_circle", circ)]
    if o == K2:
        tests.append(("sarkis", relative(K2_ALT, t)))
    for split in ("all", "early", "late"):
        m = (
            np.ones(len(rows), bool)
            if split == "all"
            else (rows.split == split).to_numpy()
        )
        spans = output.exposure_span_kms.to_numpy()[m]
        for label, alt in tests:
            summary.append(
                dict(
                    host=host,
                    split=split,
                    n=int(m.sum()),
                    comparison=label,
                    **summarize_diff((alt - v)[m]),
                    median_span_kms=np.median(spans),
                    max_span_kms=spans.max(),
                    n_span_gt_res=int(np.sum(spans > RES)),
                    max_mid_vs_mean_kms=np.max(
                        abs(v[m] - output.mean_kms.to_numpy()[m])
                    ),
                )
            )
    old_clock = replace(o, tc=star.pl_tranmid, period=star.pl_orbper)
    for key, alt in [*options(o), ("catalog_clock_only", old_clock)]:
        stress.append(
            dict(
                host=host,
                variant=key,
                P_days=alt.period,
                Tc_bjd=alt.tc,
                e=alt.ecc,
                omega_star_deg=alt.omega,
                i_deg=alt.inc,
                mstar_solar=alt.mstar,
                **summarize_diff(relative(alt, t) - v),
            )
        )
    for truth, truth_orbit in [("primary", o)] + (
        [("sarkis", K2_ALT)] if o == K2 else []
    ):
        sim = relative(truth_orbit, sub)
        for label, template in [("primary", v), *tests]:
            zero, peak = recovery(sim, template)
            stacking.append(
                {
                    "host": host,
                    "truth": truth,
                    "template": label,
                    "at_zero": zero,
                    "best_constant_shift": peak,
                }
            )
    checks = [dict(host=host, model="primary", **fit_diagnostics(o, t))]
    if o == K2:
        checks.append(dict(host=host, model="sarkis", **fit_diagnostics(K2_ALT, t)))
    return output, summary, stress, stacking, checks


def figure(d):
    fig, axes = plt.subplots(
        2, 2, figsize=(11.2, 6.6), height_ratios=[1.55, 1], sharex=True
    )
    colors = ["#075f71", "#ba6522", "#8753a2"]
    for j, (host, o) in enumerate([("GJ 436", GJ), ("K2-18", K2)]):
        a, b = axes[:, j]
        x = np.linspace(0, 1, 800)
        t = o.tc + o.period * x
        v = relative(o, t)
        circle = relative(replace(o, ecc=0), t)
        a.plot(x, v, c=colors[0], lw=2.1, label="Primary ellipse")
        a.plot(x, circle, c=colors[1], ls="--", lw=1.65, label="Updated circle")
        b.plot(x, v - circle, c=colors[1], ls="--", lw=1.5)
        if o == K2:
            alt = relative(K2_ALT, t)
            a.plot(x, alt, c=colors[2], ls="-.", lw=1.6, label="Sarkis ellipse")
            b.plot(x, v - alt, c=colors[2], ls="-.", lw=1.5)
        group = d[d.hostname == host]
        b.axhspan(-RES, RES, color="#d7e6ea", zorder=-1)
        b.scatter(
            group.phase,
            group.primary_kms - group.catalog_circle_kms,
            c=colors[0],
            s=11,
            alpha=0.72,
            linewidths=0,
        )
        for ax in (a, b):
            ax.set_xlim(0, 1)
            ax.axhline(0, color="#60737b", lw=0.7, zorder=-1)
            ax.grid(color="#dde4e8", alpha=0.7, lw=0.6)
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(labelsize=9)
        a.set_title(
            f"{host} b   /   {len(group)} observing nights",
            loc="left",
            weight="bold",
            fontsize=12,
        )
        a.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0, 0))
        b.set_xlabel("Orbital phase from inferior conjunction")
    axes[0, 0].set_ylabel("Planet − star (km/s)")
    axes[1, 0].set_ylabel("Primary − comparison (km/s)")
    fig.suptitle(
        "How far does a circular track miss?",
        x=0.08,
        y=0.985,
        ha="left",
        fontsize=18,
        weight="bold",
    )
    fig.text(
        0.08,
        0.02,
        "Dots compare with the original circular prediction at each exposure. Curves use the updated clock and mass.\nThe shaded band spans ± one resolution element at R = 115,000 (±2.61 km/s). Positive velocity means recession.",
        fontsize=9,
        color="#344b55",
    )
    fig.tight_layout(rect=(0, 0.08, 1, 0.95), h_pad=1.3, w_pad=2.2)
    fig.savefig("tracks.png", dpi=165)
    plt.close(fig)


def main():
    cat = pd.read_csv(DATA / "orbits.csv").set_index("hostname")
    sel = pd.read_csv(
        DATA / "selection.csv",
        usecols=[
            "hostname",
            "night",
            "t_min",
            "t_exptime",
            "dp_id",
            "split",
            "em_res_power",
        ],
    )
    data, finding, stress, recovery_rows, checks = [], [], [], [], []
    for host, o in [("GJ 436", GJ), ("K2-18", K2)]:
        rows = sel[sel.hostname == host].sort_values("t_min")
        assert rows.night.is_unique and (rows.em_res_power == R).all()
        d, s, sens, loss, c = tracks(host, cat.loc[host], rows, o)
        data.append(d)
        finding.extend(s)
        stress.extend(sens)
        recovery_rows.extend(loss)
        checks.extend(c)
    assert abs(Time(2457725.551189, format="jd", scale="utc").tdb.jd - K2.tc) < 1e-8
    assert abs(eclipse_phase(GJ) - 0.58759) < 0.0001
    assert abs((GJ.tc + 2045 * GJ.period) - 2460279.78627) < 0.00024
    frames = pd.concat(data, ignore_index=True)
    frames.to_csv("tracks.csv", index=False, float_format="%.9f")
    for name, rows in [
        ("comparison", finding),
        ("sensitivity", stress),
        ("recovery", recovery_rows),
        ("checks", checks),
    ]:
        df = pd.DataFrame(rows)
        df.to_csv(name + ".csv", index=False, float_format="%.9f")
        if name != "sensitivity":
            print(df.round(4).to_string(index=False))
    figure(frames)


if __name__ == "__main__":
    main()
