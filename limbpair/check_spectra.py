"""Recompute all held-out ranks with a direct weighted least squares solve."""
from itertools import permutations

import numpy as np
import pandas as pd
from scipy.linalg import lstsq

from fit import HERE, VISITS


def test():
    scores = pd.read_csv(HERE/"spectral_test.csv")
    vectors = pd.read_csv(HERE/"direction.csv")
    data = pd.read_csv(HERE/"bins.csv")
    for row in scores.itertuples():
        def pick(d):
            return d[(d["mode"] == row.mode) & (d.team == row.team)]
        v = pick(vectors)[["v"+name for name in VISITS]].to_numpy()[0]
        np.testing.assert_allclose(v@v, 1)
        assert abs(v.sum()) < 1e-8
        values = pick(data)
        assert len(values) == row.n and values.wavelength.min() >= 2.5
        arr = lambda prefix: values[[prefix+name for name in VISITS]].to_numpy()
        obs, pred, sig = arr("obs"), arr("pred"), arr("sigma")
        cost = []
        for j, candidate in enumerate(permutations(v)):
            X = np.column_stack([np.ones(4), candidate])
            model = np.array([X@lstsq(X/s[:, None], y/s)[0] for y, s in zip(obs, sig)])
            if not j:
                np.testing.assert_allclose(model, pred, atol=1e-7)
            cost.append(np.sum(((model-obs)/sig)**2))
        np.testing.assert_allclose(cost[0], row.fitted)
        assert np.sum(np.array(cost) <= cost[0]+1e-7) == row.rank
    for mode, subset in scores.groupby("mode"):
        assert len(subset) == 6 and (subset["rank"] == 1).sum() == 1
    print("All 18 rankings reproduced from per-bin measurements.")


if __name__ == "__main__":
    test()
