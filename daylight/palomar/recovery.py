"""Insert constant aperture deficits in the ground data after selection."""

import sys

import numpy as np
import pandas as pd
from reduce import windows
from scipy.spatial import cKDTree
from search import RAD, flanks, nights, pairs, queue, write, xyz

TRIALS = 8
ADJACENT = "--adjacent" in sys.argv


def simulate(q):
    rng = np.random.default_rng(20261227 + q)
    s, d, count = nights(q, ADJACENT)
    t, f, e, g = d.hmjd.values, d.flux.values, d.error.values, d.group.values
    i, j, high, _ = pairs(d, ADJACENT)
    supported = flanks(d, i, j)
    tested = s.iloc[np.unique(d.i.values[i[supported]])]
    a = windows()
    a = a[(a.q == q) & (a.deg <= 0.75)].set_index("sector")
    # Keep identical start times for shared objects in both searches. Excluding
    # position cones changes group indices but must not shift the RNG stream.
    reference = nights(q)[1] if ADJACENT else d
    all_groups = reference.drop_duplicates("group")
    season = all_groups.sector
    shared = (
        all_groups.set_index(["oid", "sector"])
        .group.loc[
            pd.MultiIndex.from_frame(d.drop_duplicates("group")[["oid", "sector"]])
        ]
        .to_numpy()
    )
    assert np.all(np.diff(np.unique(g)) == 1)
    lo, hi = a.lo.loc[season].values, a.hi.loc[season].values
    rows = []
    for days in [2, 3, 5]:
        outcome = np.zeros((TRIALS, len(shared)), dtype="u1")
        for k in range(TRIALS):
            clock = rng.uniform(lo, hi - days)[shared]
            b = clock[g[i]]
            ok = (t[i] >= b) & (t[j] <= b + days)
            l, r, B, M = i[ok], j[ok], b[ok], high[ok]
            outcome[k, g[l]] |= 1
            base = flanks(d, l, r, B, B + days)
            outcome[k, g[l[base]]] |= 2
            for bit, factor in [(4, 0.90), (8, 0.80)]:
                passed = base & (M * factor <= 0.95)
                for pos in [l, r]:
                    passed &= 1 - factor * f[pos] >= np.maximum(0.08, 3 * e[pos])
                outcome[k, g[l[passed]]] |= bit
        rows.append(
            {
                "q": q,
                "hours": 24 * days,
                "trials": TRIALS * count["included"] * len(a),
                "measured": outcome.size,
                "paired": int((outcome & 1 != 0).sum()),
                "bracketed": int((outcome & 2 != 0).sum()),
                "loss10": int((outcome & 4 != 0).sum()),
                "loss20": int((outcome & 8 != 0).sum()),
            }
        )
    return pd.DataFrame(rows), tested


def main():
    all_data, stars = zip(*(simulate(q) for q in queue().index))
    d = pd.concat(all_data, ignore_index=True)
    write(d, "short_recovery" if ADJACENT else "recovery")
    print(d.groupby("hours").sum().to_string())
    s = pd.concat(stars, ignore_index=True)
    for radius in (1, 3, 30):
        cross = cKDTree(xyz(s.ra, s.dec)).query_pairs(radius * RAD)
        print(len(s), "targets", radius, "arcsec", len(cross), "close pairs")


if __name__ == "__main__":
    main()
