"""Stress-test nominal repeats against moving clouds and catalog errors."""

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from geometry import (
    END,
    ROOT,
    SEED,
    START,
    T0,
    YEAR,
    det,
    ephemeris,
    field,
    projection,
    run,
)
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar


def make_orbit():
    t = np.arange(-35.0, END + 36)
    earth = CubicSpline(t, ephemeris(t))
    sun = CubicSpline(
        t,
        get_body_barycentric("sun", Time(START.jd + t, format="jd", scale="tdb"))
        .xyz.to_value("au")
        .T,
    )
    return earth, sun


def track(r, t, earth):
    u = np.array([r.pmra_b - r.pmra_f, r.pmdec_b - r.pmdec_f]) / r.parallax_f
    return (
        np.array([r.east, r.north])
        + (T0 + np.asarray(t)[..., None] / YEAR) * u
        + (1 - r.parallax_b / r.parallax_f) * earth(t) @ projection(r)[:2].T
    )


def closest(r, event, earth, mass, direction):
    point = track(r, event.day1, earth)
    omega = direction * 2 * np.pi * np.sqrt(mass / event.radius**3) / YEAR

    def objective(t):
        theta = omega * (t - event.day1)
        x = track(r, t, earth)
        cloud = np.stack(
            [
                point[0] * np.cos(theta) - point[1] * np.sin(theta),
                point[1] * np.cos(theta) + point[0] * np.sin(theta),
            ],
            axis=-1,
        )
        return np.linalg.norm(x - cloud, axis=-1)

    g = event.day2 + np.arange(-30, 30.01, 0.5)
    d = objective(g)
    minima = np.flatnonzero((d[1:-1] < d[:-2]) & (d[1:-1] <= d[2:])) + 1
    candidates = [(d[0], g[0]), (d[-1], g[-1])]
    brackets = [(g[0], g[1]), (g[-2], g[-1])]
    brackets.extend((g[k - 1], g[k + 1]) for k in minima)
    for bounds in brackets:
        a = minimize_scalar(objective, bounds=bounds, method="bounded", options={"xatol": 1.0e-7})
        candidates.append((a.fun, a.x))
    dist, t = min(candidates)
    return dist, t - event.day2


def perturb(r, e, earth, sun, rng):
    rot = projection(r)

    def draw(q, side):
        return rng.normal(r[q + "_" + side], r[q + "_error_" + side], 256)

    pf, pb = draw("parallax", "f"), draw("parallax", "b")
    slope = (
        np.stack([draw(q, "b") - draw(q, "f") for q in ["pmra", "pmdec"]], axis=1)
        / pf[:, None]
        / YEAR
    )
    factor = (1 - pb / pf)[:, None]
    t0 = np.array([e.day1, e.day2])
    t = np.broadcast_to(t0, (256, 2)).copy()

    def evaluate(t):
        v = slope[:, None, :] + factor[:, None, :] * (earth(t, 1) @ rot[:2].T)
        d = slope * (t[:, 0] - t[:, 1])[:, None] + factor * (
            (earth(t[:, 0]) - earth(t[:, 1])) @ rot[:2].T
        )
        return v, d

    _, d0 = evaluate(t)
    miss = np.linalg.norm(d0, axis=1)
    for _ in range(10):
        v, d = evaluate(t)
        x, y = v[:, 0], v[:, 1]
        z = det(x, y)
        z[abs(z) < 1e-14] = np.nan
        change = np.stack([-det(d, y) / z, det(x, d) / z], axis=1)
        t = np.clip(t + change, t0 - 31, t0 + 31)
    v, d = evaluate(t)
    norm = np.linalg.norm(v, axis=2)
    a = np.degrees(np.arccos(np.clip(abs((v[:, 0] * v[:, 1]).sum(1)) / norm.prod(1), 0, 1)))
    sv = sun(t) - earth(t)
    elong = np.degrees(np.arccos((sv @ rot[2]) / np.linalg.norm(sv, axis=2)))
    dt = t[:, 1] - t[:, 0]
    good = (
        (np.linalg.norm(d, axis=1) < 0.001)
        & (t[:, 0] >= 0)
        & (t[:, 1] < END)
        & (dt >= 45)
        & (dt <= 320)
        & (a >= 20)
        & (elong.min(1) >= 75)
        & (abs(t - t0).max(1) <= 30)
    )
    assert good.any()
    diff = np.quantile(abs(t[good] - t0), 0.9, axis=0)
    return {
        "stable": good.sum(),
        "miss90": np.quantile(miss, 0.9),
        "shift1": diff[0],
        "shift2": diff[1],
    }


def assess(m, events):
    rows = []
    rng = np.random.default_rng(SEED)
    earth, sun = make_orbit()
    refs = m.set_index(["source_id_f", "source_id_b"])
    for e in events.itertuples():
        r = refs.loc[(e.front, e.back), :]
        data = perturb(r, e, earth, sun, rng)
        for mass, kind in [(0.5, "mid"), (0.1, "low")]:
            for direction, tag in [(1, "ccw"), (-1, "cw")]:
                distance, dt = closest(r, e, earth, mass, direction)
                data[f"{kind}_{tag}"] = distance
                data[f"{kind}_{tag}_days"] = dt
        rows.append(data)
    out = pd.concat([events, pd.DataFrame(rows)], axis=1)
    for k in (1, 2):
        dates = pd.Timestamp(START.isot) + pd.to_timedelta(out[f"day{k}"], unit="D")
        out.insert(k + 1, f"date{k}", dates.dt.strftime("%Y-%m-%d"))
    return out


if __name__ == "__main__":
    m = field()
    e = run(m, 3)
    d = assess(m, e)
    d.to_csv(ROOT / "returns.csv", index=False)
    print(d[["stable", "miss90", "shift1", "shift2"]].describe())
    for k in ["mid", "low"]:
        print(k, (d[[f"{k}_ccw", f"{k}_cw"]].min(axis=1) <= 0.05).sum())
