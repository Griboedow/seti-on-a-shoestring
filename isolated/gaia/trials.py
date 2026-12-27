"""Measure visit-selection efficiency conditional on the observed rejection flags."""

import numpy as np
import pandas as pd
from archive import read, write
from triggers import classify


def trials():
    raw = read("epochs.csv.gz")
    data = classify(raw)
    flux = ["g_flux", "bp_flux", "rp_flux"]
    results = []
    for arm, mask in [("random", data.enough), ("rejected", data.enough & data.clipped)]:
        rng = np.random.default_rng(1325001)
        ix = np.array([rng.choice(g.index) for _, g in data[mask].groupby("source_id")])
        baseline = data.loc[ix, "test"]
        for loss in (0.0, 0.025, 0.05, 0.10, 0.20, -0.10):
            t = raw.copy()
            t.loc[ix, flux] = raw.loc[ix, flux] * (1 - loss)
            v = classify(t).loc[ix]
            side = "rise" if loss < 0 else "dip"
            hit = v[side] & v[side + "_both"]
            results.append(
                {
                    "sample": arm,
                    "loss": loss,
                    "n": len(ix),
                    "g_only_or_both": v[side].sum(),
                    "three_bands": hit.sum(),
                    "new_three_bands": (hit & ~baseline).sum() if loss >= 0 else np.nan,
                }
            )
    return pd.DataFrame(results)


if __name__ == "__main__":
    a = trials()
    write(a, "trials.csv")
    print(a.to_string(index=False))
