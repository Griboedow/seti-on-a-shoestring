"""Post hoc precision and robustness check. See precision.md."""

import numpy as np
import pandas as pd

from orbits import Window, read, save
from sensitivity import mock, wilson


def main():
    _, t, _, x = read()
    w = Window(t)
    observed = w.trial(x)[0]["K"]
    groups = w.strata(2)
    rows = []
    for seed, spread in [(139180, 0.0), (139181, 0.2)]:
        rng = np.random.Generator(np.random.PCG64(seed))
        counts = []
        proposals = 0
        for _ in range(100):
            batch = []
            for _ in range(200):
                y, _, _, n = mock(rng, w, x, 4, groups, spread_deg=spread)
                batch.append(y)
                proposals += n
            counts.extend(w.scores(np.array(batch)))
        k = np.asarray(counts)
        low = k <= observed
        left, right = wilson(low)
        out = {
            "seed": seed,
            "tilt_sigma_deg": spread,
            "pairs": 4,
            "accepted": len(k),
            "proposals": proposals,
            "K_median": np.median(k),
            "at_most_observed": low.sum(),
            "fraction": low.mean(),
            "ci_lower": left,
            "ci_upper": right,
        }
        out.update({f"K_{v}": n for v, n in enumerate(np.bincount(k, minlength=14))})
        rows.append(out)
    save(rows, "precision.csv")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
