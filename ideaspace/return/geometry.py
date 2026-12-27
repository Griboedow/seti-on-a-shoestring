"""Find true self-intersections, as distinct from repeated angular radii."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.interpolate import CubicSpline
from scipy.optimize import root

ROOT = Path(__file__).resolve().parent
START = Time("2027-01-01", scale="tdb")
T0 = (START.jd - 2457389.0) / 365.25  # J2016.0
YEAR = 365.25
END = 731.0
SEED = 61227


def read(k):
    return pd.read_csv(ROOT / f"{k}.csv.gz")


def field():
    gcns = read("foreground").set_index("idx_in")
    z = read("field")
    z = z[
        z[
            [
                "ra",
                "dec",
                "pmra",
                "pmdec",
                "parallax",
                "ra_error",
                "dec_error",
                "pmra_error",
                "pmdec_error",
                "parallax_error",
                "ruwe",
            ]
        ]
        .notna()
        .all(axis=1)
    ]
    dup = z.duplicated_source.astype(str).str.lower()
    assert set(dup.unique()) <= {"true", "false", "1", "0", "t", "f"}
    z = z[
        (z.ruwe < 1.4)
        & (z.ipd_frac_multi_peak <= 2)
        & (z.visibility_periods_used >= 9)
        & dup.isin(["false", "0", "f"])
    ]
    z = z.merge(
        gcns[["source_id", "ra", "dec"]].add_prefix("gc_"), left_on="idx_in", right_index=True
    )
    near = (
        np.hypot(((z.ra - z.gc_ra + 180) % 360 - 180) * np.cos(np.radians(z.dec)), z.dec - z.gc_dec)
        * 3600
        < 1
    )
    front = z[
        (z.source_id == z.gc_source_id)
        & near
        & (z.parallax >= 20)
        & (z.parallax >= 20 * z.parallax_error)
    ]
    back = z[
        z.phot_g_mean_mag.between(13, 18.5)
        & (z.parallax.abs() < 4)
        & (z.parallax_error < 1)
        & (z.phot_variable_flag != "VARIABLE")
    ]
    m = front.merge(back, on="idx_in", suffixes=("_f", "_b"), validate="1:m")
    east = ((m.ra_b - m.ra_f + 180) % 360 - 180) * np.cos(np.radians(m.dec_f)) * 3.6e6
    north = (m.dec_b - m.dec_f) * 3.6e6
    m["east"] = east / m.parallax_f
    m["north"] = north / m.parallax_f
    sep = np.hypot(east, north)
    m["sep"] = sep / 1000
    m["radius"] = sep / m.parallax_f
    ok = m[m.sep.between(6, 20) & m.radius.between(100, 800)].copy()
    print(
        "foreground, quality hosts, paired, selected",
        len(gcns),
        len(front),
        len(m),
        len(ok),
        ok.source_id_f.nunique(),
        flush=True,
    )
    return ok


def ephemeris(t):
    return (
        get_body_barycentric("earth", Time(START.jd + np.asarray(t), format="jd", scale="tdb"))
        .xyz.to_value("au")
        .T
    )


def projection(r):
    a, d = np.radians([r.ra_f, r.dec_f])
    return np.array(
        [
            [-np.sin(a), np.cos(a), 0],
            [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)],
            [np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)],
        ]
    )


def det(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def seeds(t, xy):
    # Exclude pairs of segments without overlapping east/north bounding boxes.
    v = np.diff(xy, axis=0)
    lo = np.minimum(xy[:-1], xy[1:])
    hi = np.maximum(xy[:-1], xy[1:])
    i, j = np.nonzero(
        (t[:-1][None, :] - t[1:, None] <= 320)
        & (t[1:][None, :] - t[:-1, None] >= 45)
        & (lo[:, 0, None] <= hi[None, :, 0])
        & (lo[:, 1, None] <= hi[None, :, 1])
        & (lo[None, :, 0] <= hi[:, 0, None])
        & (lo[None, :, 1] <= hi[:, 1, None])
    )
    div = det(v[i], v[j])
    ok = abs(div) > 1.0e-14
    i, j, div = i[ok], j[ok], div[ok]
    diff = xy[j] - xy[i]
    u, w = det(diff, v[j]) / div, det(diff, v[i]) / div
    mask = (u >= 0) & (u < 1) & (w >= 0) & (w < 1)
    return np.stack((t[i] + u * np.diff(t)[i], t[j] + w * np.diff(t)[j]), axis=1)[mask]


def angle(v):
    return np.degrees(
        np.arccos(np.clip(abs(v[0] @ v[1]) / np.prod(np.linalg.norm(v, axis=1)), 0, 1))
    )


def run(pairs, step):
    grid = np.arange(-2, 735)
    pos = ephemeris(grid)
    spline = CubicSpline(grid, pos)
    sun = CubicSpline(
        grid,
        get_body_barycentric("sun", Time(START.jd + grid, format="jd", scale="tdb"))
        .xyz.to_value("au")
        .T,
    )
    t = np.r_[np.arange(0, END, step), END]
    output = []
    controls = 0
    for r in pairs.itertuples():
        b = projection(r)
        u = np.array([r.pmra_b - r.pmra_f, r.pmdec_b - r.pmdec_f]) / r.parallax_f
        if np.linalg.norm(u) < 1.0e-8:
            continue
        slope = u / YEAR
        p = b[:2].T * (1 - r.parallax_b / r.parallax_f)
        offset = np.array([r.east, r.north]) + T0 * u
        linear = t[:, None] * slope
        # A nonstationary straight line cannot pass the angle cut.
        assert angle(np.stack([slope, slope])) < 0.001
        if step == 3:
            controls += len(seeds(t, linear))

        def curve(q, p=p, slope=slope):
            return spline(q) @ p + q[:, None] * slope

        def residual(q):
            z = curve(q)
            return z[0] - z[1]

        for guess in seeds(t, curve(t)):
            fit = root(residual, guess)
            q = fit.x
            if not fit.success or not (0 <= q[0] and q[1] < END and 45 <= q[1] - q[0] <= 320):
                continue
            velocity = spline(q, 1) @ p + slope
            theta = angle(velocity)
            obs = ephemeris(q)
            eq = obs @ p + q[:, None] * slope
            err = np.linalg.norm(eq[0] - eq[1])
            sv = sun(q) - obs
            elong = np.degrees(np.arccos((sv @ b[2]) / np.linalg.norm(sv, axis=1)))
            if err >= 0.001 or min(elong) < 75 or theta < 20:
                continue
            x = eq.mean(0) + offset
            radius = np.linalg.norm(x)
            days = 0.1 / np.linalg.norm(velocity, axis=1)
            drift = (
                2 * radius * abs(np.sin(np.pi * (q[1] - q[0]) / YEAR * np.sqrt(0.5 / radius**3)))
            )
            output.append(
                {
                    "front": r.source_id_f,
                    "back": r.source_id_b,
                    "day1": q[0],
                    "day2": q[1],
                    "angle": theta,
                    "elong1": elong[0],
                    "elong2": elong[1],
                    "residual": err,
                    "radius": radius,
                    "duration1": days[0],
                    "duration2": days[1],
                    "drift": drift,
                }
            )
    if step == 3:
        print("Straight-line intersections", controls)
        assert controls == 0
    print(f"{step}-day scan: {len(output)} returns", flush=True)
    return pd.DataFrame(output)


if __name__ == "__main__":
    d = field()
    e = run(d, 3)
    if len(e):
        (ROOT / "scratch").mkdir(exist_ok=True)
        e.to_csv(ROOT / "scratch/events.csv", index=False)
        print(e[["angle", "elong1", "radius", "drift"]].describe())
        z = run(d, 1)
        pd.testing.assert_frame_equal(e[["front", "back"]], z[["front", "back"]], check_exact=True)
        pd.testing.assert_frame_equal(e, z, atol=1.0e-5, rtol=1.0e-6)
