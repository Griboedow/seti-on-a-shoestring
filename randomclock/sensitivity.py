"""Conditional recovery at the published timestamps. No photometry or new data."""

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from orbits import (
    DEPTH,
    DUR,
    EDEPTH,
    EDUR,
    Window,
    null_scores,
    rank,
    read,
    relabel,
    save,
    transit,
    valid,
)


def mock(rng, w, x, count, groups, spread_deg=0.0):
    """Random disjoint possible returns, one common plane and empirical error bars."""
    for attempt in range(1, 10001):
        occupied = set()
        picked = []
        if count:
            for v in rng.permutation(len(w.i)):
                i, j = w.i[v], w.j[v]
                if i not in occupied and j not in occupied:
                    occupied.update([i, j])
                    picked.append(v)
                if len(picked) == count:
                    break
            if len(picked) != count:
                continue
        sx = x[relabel(rng, len(x), groups, 1)[0]]
        u = np.nan
        if count:
            u = rng.uniform(0, 0.95 / w.a[picked].max())
            depths = rng.choice(x[:, DEPTH], count, replace=True)
            sizes = np.sqrt(depths / 1e6)
            assert np.all(w.a[picked] * u < 1 - sizes)
            tilts = u
            if spread_deg:
                # The optional perturbation belongs only to precision.py.
                angle = np.arccos(u) + np.deg2rad(rng.normal(0, spread_deg, count))
                tilts = np.abs(np.cos(angle))
                if np.any(w.a[picked] * tilts > 1 - sizes):
                    continue
            duration = transit(w.p[picked], w.a[picked], sizes, tilts)
            for slots in [w.i[picked], w.j[picked]]:
                sx[slots, DUR] = duration + rng.normal(size=count) * sx[slots, EDUR]
                sx[slots, DEPTH] = depths + rng.normal(size=count) * sx[slots, EDEPTH]
        if np.all(sx > 0) and valid(w.t, sx):
            return sx, np.asarray(picked, dtype=int), u, attempt
    raise RuntimeError(f"No valid mock after 10000 attempts at {count} pairs")


def wilson(passed):
    ci = binomtest(int(np.sum(passed)), len(passed)).proportion_ci(method="wilson")
    return ci.low, ci.high


def main():
    _, t, _, x = read()
    w = Window(t)
    observed = w.trial(x)[0]["K"]
    groups = w.strata(2)
    raw = []
    summary = []
    for count in (0, 2, 4, 6, 8, 10):
        seed = 139150 + count
        rng = np.random.Generator(np.random.PCG64(seed))
        for rep in range(300):
            y, edges, u, tries = mock(rng, w, x, count, groups)
            g = w.intervals(y)
            solution = w.best(g.low, g.high)
            score = len(solution)
            genuine = int(np.sum((g.low[edges] <= u) & (u <= g.high[edges])))
            assert genuine <= score
            reference = null_scores(rng, w, y, 2, 199)
            p = rank(score, reference)
            raw.append(
                {
                    "pairs": count,
                    "seed": seed,
                    "rep": rep,
                    "proposals": tries,
                    "true_u": u,
                    "true_edges_compatible": genuine,
                    "K": score,
                    "at_most_observed": score <= observed,
                    "null_ge": (reference >= score).sum(),
                    "p": p,
                    "flag": (score >= 3 and p <= 0.01),
                }
            )
        tab = pd.DataFrame(raw[-300:])
        lo, hi = wilson(tab.flag)
        zl, zh = wilson(tab.at_most_observed)
        r = {
            "pairs": count,
            "n": len(tab),
            "detected": tab.flag.sum(),
            "power": tab.flag.mean(),
            "power_low": lo,
            "power_high": hi,
            "K_median": tab.K.median(),
            "K_min": tab.K.min(),
            "K_max": tab.K.max(),
            "at_most_observed": tab.at_most_observed.sum(),
            "low_fraction": tab.at_most_observed.mean(),
            "low_fraction_lo": zl,
            "low_fraction_hi": zh,
            "compatible_mean": tab.true_edges_compatible.mean(),
            "proposals": tab.proposals.sum(),
        }
        summary.append(r)
        print(pd.DataFrame([r]).round(4).to_string(index=False), flush=True)
    save(raw, "mock_scores.csv")
    save(summary, "power.csv")
    s = pd.DataFrame(raw).groupby(["pairs", "K"]).size().reset_index(name="n")
    save(s, "mock_counts.csv")


if __name__ == "__main__":
    main()
