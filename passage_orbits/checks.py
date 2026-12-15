"""Numerical checks of signs, timing windows, eccentric roots and formal-error propagation."""

import itertools
import json

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from eccentric import W0, W1, solve
from inputs import ROOT, catalogs
from propagate import DAY, LC, TAU, flight, miss, opportunities


def brute():
    rng = np.random.default_rng(116)
    u = (np.arange(100000) + 0.5) / 100000 - 0.5
    worst = 0.0
    for a, b, r in rng.uniform([-2, -2, 0], [2, 2, 1], (64, 3)):
        second = u + r - np.rint(u + r)
        direct = np.mean((abs(u + a) > 1.5) | (abs(second + b) > 1.5))
        worst = max(worst, abs(direct - miss(a * LC, b * LC, r * LC)))
    assert worst < 3e-5
    assert np.isclose(miss(0.0, 0.0, 0.77 * LC), 0)
    assert np.isclose(miss(1.5 * LC, 1.5 * LC, 0.5 * LC), 1)
    assert np.isclose(miss(1.5 * LC, 1.5 * LC, 1.0 * LC), 0.5)
    return worst


def external(s, d):
    """Solve the phase equation from scratch at all 16 corners of the catalog box."""
    h = opportunities(s)
    c = d.set_index("kepoi_name")
    src = c.loc[h.src]
    dst = c.loc[h.dst]
    p, q, t0, t1, dt, t, a, b, _theta = (
        h[["p", "q", "t0", "t1", "travel", "departure", "a", "b", "theta"]].to_numpy().T
    )
    l0, l1 = src.light.to_numpy(), dst.light.to_numpy()
    cycle = np.rint((t + dt - t1) / q - (t - t0) / p - 0.5)

    def clock(pn, qn, e0, e1):
        transfer = flight(pn, qn)
        launch = (cycle + 0.5 + e1 / qn - e0 / pn - transfer / qn) / (1 / qn - 1 / pn)
        return launch, transfer

    d0, d1 = 30 * np.cos(t), 30 * np.sin(t)
    dep, _ = clock(p, q, t0 + d0 / DAY, t1 + d1 / DAY)
    drift = max(abs((dep - t) * DAY - a * d0 - b * d1))
    assert drift < 1.0e-6
    mx = np.zeros_like(t)
    for i, j, k, m in itertools.product([-2, 2], repeat=4):
        pn = p + i * src.koi_period_err1.to_numpy()
        qn = q + j * dst.koi_period_err1.to_numpy()
        e0 = t0 + k * src.koi_time0bk_err1.to_numpy() + l0 / DAY
        e1 = t1 + m * dst.koi_time0bk_err1.to_numpy() + l1 / DAY
        tn, tau = clock(pn, qn, e0, e1)
        projection = np.cos(TAU * (tn - e0) / pn)
        maxshift = np.maximum(
            abs((tn - t) * DAY - l0 * projection),
            abs((tn + tau - t - dt) * DAY + l1 * projection),
        )
        mx = np.maximum(mx, maxshift)
    h["l0"] = l0
    h["l1"] = l1
    h["check"] = mx <= LC
    r = pd.read_csv(ROOT / "directions.csv")
    disagreement = {}
    exact_coverage = r.coverage_cut & (r.safe >= 0.9)
    for label, flag in [("early", True), ("late", False)]:
        exact = h[h.early == flag].groupby("direction").check.mean()
        diff = abs(exact - r[label + "_box_pass"])
        disagreement[label] = {
            "directions": int((diff > 1e-8).sum()),
            "net_count_changes_summed_absolute": round(
                (diff * r[label + "_nominal"]).sum()
            ),
        }
        exact_coverage &= exact >= 0.9
    return h, {
        "maximum_linear_shift_difference_min": drift,
        "box_fraction_differences": disagreement,
        "precise_screen_changes": int((r.precise != exact_coverage).sum()),
    }


def independent(row, e, u, v):
    """Use the standard half-angle formula and scalar bracketing as a second solver."""

    def orbit(angle, peri):
        f = angle - peri
        E = 2 * np.arctan2(
            np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2)
        )
        E += TAU * np.rint((f - E) / TAU)
        return E - e * np.sin(E), 1 - e * np.cos(E)

    m0, u0 = orbit(0, u)
    m1, u1 = orbit(0, v)
    h = row.p ** (2 / 3)
    k = row.q ** (2 / 3)

    def offsets(theta):
        x, r = orbit(theta, u)
        y, s = orbit(theta + np.pi, v)
        t = row.l0 * u0 + row.p * DAY / TAU * (x - m0 - row.theta)
        a = row.l1 * u1 + row.q * DAY / TAU * (y - m1 - row.theta - np.pi)
        duration = DAY * (0.5 * ((h * r + k * s) / 2) ** 1.5 - row.travel)
        return (
            t - row.l0 * r * np.cos(theta),
            a + row.l1 * s * np.cos(theta),
            a - t - duration,
        )

    angle = brentq(
        lambda x: offsets(x)[-1], row.theta - np.pi, row.theta + np.pi, xtol=1e-13
    )
    return offsets(angle)[:2]


def elliptic(h):
    x = h[h.early].sample(n=1024, random_state=543)
    stats = {}
    grid = TAU * (np.arange(16) + 0.5) / 16
    for e in (0.001, 0.01):
        a, b, ok = solve(x, e)
        d, f, valid = solve(x, e, True, np.repeat(grid, 16), np.tile(grid, 16))
        assert np.array_equal(ok, valid)
        travel = x.travel.to_numpy()[ok, None] * DAY
        diff = miss(a[ok], b[ok], travel).mean() - miss(d[ok], f[ok], travel).mean()
        worst = 0.0
        for i in np.flatnonzero(ok)[:12]:
            for j in [0, 5, 21, 45]:
                pred = independent(x.iloc[i], e, W0[j], W1[j])
                worst = max(worst, abs(a[i, j] - pred[0]), abs(b[i, j] - pred[1]))
        assert worst < 1e-4
        stats[str(e)] = {
            "grid_eight_minus_sixteen": float(diff),
            "max_scalar_error_min": float(worst),
        }
    return stats


if __name__ == "__main__":
    d, s = catalogs()
    x, results = external(s, d)
    results["max_cadence_fraction_error"] = float(brute())
    results["eccentric"] = elliptic(x)
    (ROOT / "checks.json").write_text(json.dumps(results, indent=2) + "\n")
    print(results)
