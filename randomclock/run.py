"""Run the fixed primary relabeling, geometry checks, and timing perturbations."""

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from orbits import LIMIT, Window, null_scores, rank, read, save, transit, valid


def table(w, events, shapes):
    result, g, chosen = w.trial(shapes)
    lo, hi = g.low[chosen].max(), g.high[chosen].min()
    assert lo <= hi
    u = (lo + hi) / 2
    angles = np.rad2deg(np.arccos([hi, lo]))
    ok = g.low <= g.high
    compatible = ok & (g.low <= u) & (g.high >= u)
    d = transit(w.p, w.a, g.k, u)
    q = g.shape_q + ((d - g.mean) / g.width) ** 2
    assert np.max(q[chosen]) <= LIMIT + 1e-8
    print("illustrative range, degrees", angles)
    frame = pd.DataFrame(
        {
            "first": events[w.i],
            "second": events[w.j],
            "period_d": w.p,
            "a_over_R": w.a,
            "shape_q": g.shape_q,
            "shape_allowed": g.shape_q <= LIMIT,
            "radius_ratio": g.k,
            "depth_mean_ppm": g.dmean,
            "duration_mean_h": g.mean,
            "duration_width_h": g.width,
            "min_full_duration_h": g.minimum,
            "max_duration_h": g.maximum,
            "possible": ok,
            "u_min": np.where(ok, g.low, np.nan),
            "u_max": np.where(ok, g.high, np.nan),
            "i_min_deg": np.rad2deg(np.arccos(np.where(ok, g.high, np.nan))),
            "i_max_deg": np.rad2deg(np.arccos(np.where(ok, g.low, np.nan))),
            "example": np.isin(np.arange(len(w.i)), chosen),
            "example_inclination_deg": np.where(
                compatible, np.rad2deg(np.arccos(u)), np.nan
            ),
            "example_duration_h": np.where(compatible, d, np.nan),
            "example_b": np.where(compatible, w.a * u, np.nan),
            "example_q": np.where(compatible, q, np.nan),
        }
    )
    save(frame, "edges.csv")
    print(
        "pairs after timing, shape, geometry",
        len(w.i),
        frame.shape_allowed.sum(),
        ok.sum(),
    )
    print(frame[frame.possible].round(5).to_string(index=False))
    return result


def variants():
    models = [
        ("reference", False, {}),
        ("with_event_2", True, {}),
        ("smaller_star", False, {"radius": 1.09}),
        ("larger_star", False, {"radius": 1.17}),
        ("pointlike", False, {"point": True}),
        ("no_extra_width", False, {"allowance": 0.0}),
        ("double_width", False, {"allowance": 0.10}),
    ]
    out = []
    for label, second, parameters in models:
        ids, t, _, x = read(second)
        w = Window(t, **parameters)
        stats, g, _chosen = w.trial(x)
        row = dict(
            model=label,
            n=len(ids),
            radius=w.radius,
            allowance=w.allowance,
            pointlike=w.point,
            **stats,
            possible_edges=np.sum(g.low <= g.high),
        )
        out.append(row)
    save(out, "variants.csv")
    print(pd.DataFrame(out).to_string(index=False))


def main():
    events, t, te, shapes = read()
    w = Window(t)
    assert valid(t, shapes)
    test = table(w, events, shapes)
    print("observed", test)
    variants()
    rows = []
    counts = []
    for pieces, n, seed in [(2, 49999, 139139), (1, 9999, 139140), (4, 9999, 139141)]:
        rng = np.random.Generator(np.random.PCG64(seed))
        scores = null_scores(rng, w, shapes, pieces, n)
        k = test["K"]
        p = rank(k, scores)
        number = np.sum(scores >= k)
        ci = binomtest(number, n).proportion_ci(method="wilson")
        rows.append(
            {
                "parts": pieces,
                "seed": seed,
                "n": n,
                "observed": k,
                "less": (scores < k).sum(),
                "equal": (scores == k).sum(),
                "greater": (scores > k).sum(),
                "rank_ge": p,
                "mc_low": ci.low,
                "mc_high": ci.high,
            }
        )
        print(rows[-1], flush=True)
        for j, v in enumerate(np.bincount(scores, minlength=1 + min(w.index.shape))):
            counts.append({"parts": pieces, "K": j, "n": v, "fraction": v / n})
    save(rows, "ranks.csv")
    save(counts, "null_counts.csv")
    rng = np.random.Generator(np.random.PCG64(139142))
    jitters = []
    for _ in range(2000):
        times = t + rng.normal(size=len(t)) * te
        test, _, _ = Window(times).trial(shapes)
        jitters.append(test)
    h = pd.DataFrame(jitters).value_counts(sort=False).reset_index(name="n")
    save(h, "timing_jitter.csv")
    print(h.to_string(index=False))


if __name__ == "__main__":
    main()
