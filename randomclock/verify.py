"""Independent checks for geometry, graph assignments and the published summaries."""

import itertools
from math import asin, cos, pi, sin, sqrt

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from orbits import LIMIT, ROOT, Window, read, save, valid


def from_positions(period, size, u, radius=1.14):
    """Solve contact by placing the body on a 3D circle in SI units."""
    a = (1.3271244e20 * (86400 * period) ** 2 / (4 * pi**2)) ** (1 / 3)
    r = radius * 695700000

    def displacement(theta):
        x = a * sin(theta)
        y = a * u * cos(theta)
        return (x * x + y * y) / (r * r) - (1 + size) ** 2

    theta = brentq(displacement, 0, pi / 2, xtol=1.0e-15)
    return 24 * period * theta / pi


def noiseless():
    # A constructed schedule with exactly two consecutive crossings per body.
    # Unique depths give a known solution independent of the matching algorithm.
    period = np.array([44, 46, 48, 50, 53, 56], dtype=float)
    start = np.array([0, 5, 10, 15, 20, 25], dtype=float)
    t = np.r_[start, start + period]
    base_u = 0.013
    depth = np.array([100, 140, 180, 220, 260, 300.0])
    duration = np.array(
        [from_positions(p, sqrt(d / 1e6), base_u) for p, d in zip(period, depth)]
    )
    x = np.tile(
        np.column_stack([duration, np.full(6, 1e-6), depth, np.full(6, 1e-5)]), (2, 1)
    )
    w = Window(t, allowance=0)
    stats, g, chosen = w.trial(x)
    assert stats["K"] == 6 and np.array_equal(w.i[chosen], np.arange(6))
    assert np.array_equal(w.j[chosen], np.arange(6, 12))
    left = max(g.low[chosen])
    right = min(g.high[chosen])
    assert left <= base_u <= right
    estimate = (left + right) / 2
    assert abs(estimate - base_u) < 1e-10
    assert abs(np.rad2deg(np.arccos(estimate) - np.arccos(base_u))) < 1e-7
    print(
        "PASS six planted orbits",
        np.round(np.rad2deg(np.arccos([base_u, estimate])), 10),
    )
    # With the primary systematic tolerance the same six orbits must still fit.
    stats, g, chosen = Window(t).trial(x)
    assert stats["K"] == 6 and max(g.low[chosen]) <= base_u <= min(g.high[chosen])
    # Force two edges to compete for the same right vertex and meet at equality.
    ids = [w.index[0, 0], w.index[1, 0], w.index[1, 1]]
    assert min(ids) >= 0
    lo = np.full(len(w.i), np.inf)
    hi = -lo.copy()
    lo[ids] = [0.01, 0.011, 0.012]
    hi[ids] = [0.012, 0.015, 0.014]
    assert set(w.best(lo, hi)) == {ids[0], ids[2]}
    lo[ids[2]] = 0.012001
    assert len(w.best(lo, hi)) == 1
    print("PASS competing vertices and coincident interval endpoints")


def direct_interval(x, y, period):
    """Compute each end by nested numerical roots, with no inverse chord formula."""
    di, si, zi, ei = x
    dj, sj, zj, ej = y
    q0 = (di - dj) ** 2 / (si**2 + sj**2) + (zi - zj) ** 2 / (ei**2 + ej**2)
    if q0 > LIMIT:
        return None
    d = (di * sj**2 + dj * si**2) / (si**2 + sj**2)
    variance = (si * sj) ** 2 / (si**2 + sj**2) + (0.05 * d) ** 2
    z = (zi * ej**2 + zj * ei**2) / (ei**2 + ej**2)
    k = sqrt(z / 1e6)
    max_cos = (
        (1 - k)
        * 1.14
        * 695700000
        / (1.3271244e20 * (86400 * period) ** 2 / (4 * pi**2)) ** (1 / 3)
    )
    tol = sqrt((LIMIT - q0) * variance)

    def f(u):
        return from_positions(period, k, u) - d

    if f(0) < -tol or f(max_cos) > tol:
        return None
    lo = 0.0 if f(0) <= tol else brentq(lambda u: f(u) - tol, 0, max_cos, xtol=1e-15)
    hi = (
        max_cos
        if f(max_cos) >= -tol
        else brentq(lambda u: f(u) + tol, 0, max_cos, xtol=1e-15)
    )
    return lo, hi


def observed():
    ids, t, _, x = read()
    assert valid(t, x)
    w = Window(t)
    stats, g, _ = w.trial(x)
    edges = []
    n = 0
    for i, j in itertools.combinations(range(len(t)), 2):
        period = t[j] - t[i]
        # Independently lay out the predicted centers within the whole interval.
        cycles = int(np.ceil((t[-1] - t[0]) / period)) + 1
        predicted = t[i] + period * np.arange(-cycles, cycles + 1)
        # One point of roundoff at an endpoint should not change the count.
        if np.sum((predicted >= t[0] - 1e-10) & (predicted <= t[-1] + 1e-10)) != 2:
            continue
        n += 1
        e = w.index[i, j - w.split]
        assert e != -1
        sol = direct_interval(x[i], x[j], period)
        if sol is None:
            assert g.high[e] < g.low[e]
        else:
            assert np.allclose(sol, [g.low[e], g.high[e]], rtol=0, atol=2e-10)
            edges.append((ids[i], ids[j], *sol))
    assert n == len(w.i)
    # Exhaust every subset of viable edges, rejecting repeated observations.
    complete = []
    for size in range(1, len(edges) + 1):
        for take in itertools.combinations(edges, size):
            events = {e for u, v, _, _ in take for e in [u, v]}
            if len(events) != 2 * size:
                continue
            left = max(lo for a, b, lo, hi in take)
            right = min(hi for a, b, lo, hi in take)
            if left <= right:
                complete.append(
                    {
                        "K": size,
                        "assignment": " ".join(f"{i}-{j}" for i, j, _, _ in take),
                        "i_min_deg": 90 - asin(right) * 180 / pi,
                        "i_max_deg": 90 - asin(left) * 180 / pi,
                    }
                )
    assert max(r["K"] for r in complete) == stats["K"]
    print(
        "PASS independent numerical contacts and exhaustive subsets",
        len(edges),
        stats["K"],
    )
    return pd.DataFrame(complete)


def compare_searches():
    """Exhaustively check the interval search on arbitrary small graphs."""
    _, t, _, x = read()
    w = Window(t)
    rng = np.random.default_rng(8675309)

    def branch(edges, pos, seen, left, right):
        best = 0
        for v, (i, j, lo, hi) in enumerate(edges[pos:], pos):
            if i in seen or j in seen or left > hi or right < lo:
                continue
            next_size = branch(
                edges, v + 1, seen | {i, j}, max(left, lo), min(right, hi)
            )
            best = max(best, 1 + next_size)
        return best

    for _ in range(500):
        # Even configurations with overlaps are valid tests of the optimizer.
        g = w.intervals(rng.permutation(x))
        edges = [
            (i, j, lo, hi) for i, j, lo, hi in zip(w.i, w.j, g.low, g.high) if lo <= hi
        ]
        assert branch(edges, 0, set(), 0, 1) == len(w.best(g.low, g.high))
    print("PASS exhaustive matching on 500 additional random labelings")


def files():
    r = pd.read_csv(ROOT / "ranks.csv")
    h = pd.read_csv(ROOT / "null_counts.csv")
    for row in r.itertuples():
        g = h[h.parts == row.parts]
        assert g.n.sum() == row.n and g[g.K == row.observed].n.sum() == row.equal
        assert (g[g.K >= row.observed].n.sum() + 1) / (row.n + 1) == row.rank_ge
    p = pd.read_csv(ROOT / "power.csv")
    m = pd.read_csv(ROOT / "mock_scores.csv")
    assert (m.true_edges_compatible <= m.K).all()
    assert ((m.null_ge + 1) / 200 == m.p).all()
    assert (((m.K >= 3) & (m.p <= 0.01)) == m.flag).all()
    for row in p.itertuples():
        z = m[m.pairs == row.pairs]
        assert len(z) == row.n == 300
        assert (
            np.isclose(z.flag.mean(), row.power)
            and z.at_most_observed.sum() == row.at_most_observed
        )
    precision = pd.read_csv(ROOT / "precision.csv")
    observed = int(r.loc[r.parts == 2, "observed"].iloc[0])
    for row in precision.itertuples():
        counts = np.array([getattr(row, f"K_{i}") for i in range(14)])
        assert counts.sum() == row.accepted == 20000
        assert counts[: observed + 1].sum() == row.at_most_observed
        assert np.isclose(row.fraction, row.at_most_observed / row.accepted)
    print("PASS ranks with ties and conditional injection counts")


if __name__ == "__main__":
    noiseless()
    compare_searches()
    solutions = observed()
    print(solutions[solutions.K == solutions.K.max()].to_string(index=False))
    save(solutions, "assignments.csv")
    files()
