"""Simulate three bursts of solids and test uncorrelated abundance errors."""
import numpy as np
import pandas as pd

from budget import catalog, read_vector
from minerals import PLANES, eligible, polygons, references, score


def run(i, row, refs):
    rng = np.random.default_rng([221926, i])
    ix = rng.integers(len(refs), size=(128, 3))
    ages = float(row.t_Mg)*rng.uniform(size=(128, 3))
    weights = rng.exponential(size=(128, 3))
    trials = {}
    for plane in PLANES:
        times = read_vector(row, plane, "t_{}")
        errors = read_vector(row, plane, "log({}/H(e))e")
        template = refs[list(plane)].to_numpy()[ix]
        observed = (weights[:, :, None]*template*np.exp(-ages[:, :, None]/times)).sum(axis=1)
        ratio = np.log10(observed[:, :2]/observed[:, 2:])
        outer = polygons(refs, row, plane, 1, 64)[0]
        np.testing.assert_array_equal(score(*ratio.T, outer), 0)
        meas = rng.normal(0., errors, size=(128, 1, 3))
        noise = rng.normal(0., errors, size=(128, 2049, 3))
        noise[:, 0, :] = 0.
        total = meas + noise
        x, y = (ratio[:, None, :] + total[:, :, :2] - total[:, :, 2:]).transpose(2, 0, 1)
        for value in [-1., -.6, -.3, 0., .3, .6, 1.]:
            result = score(x, y+value, outer)
            high = (result[:, 0] == 1) & ((result[:, 1:] == 1).mean(axis=1) >= .95)
            low = (result[:, 0] == -1) & ((result[:, 1:] == -1).mean(axis=1) >= .95)
            trials.setdefault(value, {})[plane[1]] = high.astype(int)-low.astype(int)
    for shift, tests in trials.items():
        a, b = tests["Ca"], tests["Ti"]
        yield dict(id=i, star=row.Star, shift=shift, trials=len(a),
                   calcium_high=(a == 1).sum(), calcium_low=(a == -1).sum(),
                   titanium_high=(b == 1).sum(), titanium_low=(b == -1).sum(),
                   both_high=((a == 1) & (b == 1)).sum(), both_low=((a == -1) & (b == -1)).sum())


if __name__ == "__main__":
    refs = references()
    records = []
    for i, row in catalog().iterrows():
        if all(eligible(row, plane) for plane in PLANES):
            records.extend(run(i, row, refs))
    df = pd.DataFrame(records)
    df.to_csv("mixtures.csv", index=False)
    print(df.groupby("shift")[df.columns[3:]].sum().to_string())
