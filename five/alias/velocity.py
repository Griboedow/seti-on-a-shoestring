"""Bounds on the velocity span for a circular orbit with arbitrary phase."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent


def main():
    rows = []
    for offset in [0, 2, 5]:
        # Largest possible gap between visits, including the wrap to the next orbit.
        gap = max((32 + 2*offset) / 128, 1 - (96 - 2*offset) / 131)
        bound = 2*5.7*np.cos(np.pi*gap)
        grid_min = np.inf
        for changes in set(product((-offset, offset), repeat=4)):
            times = 32*np.arange(4)+changes
            for period in np.linspace(128, 131, 31):
                phases = np.arange(3600)[:,None]/3600 + times/period
                spans = np.ptp(5.7*np.cos(2*np.pi*phases), axis=1)
                grid_min = min(grid_min, spans.min())
        assert grid_min >= bound - 1e-10
        for sigma in [1, 2]:
            diff = np.sqrt(2)*sigma
            threshold = norm.isf(.01/(2*6))*diff
            # At least the signed difference of the two true extreme visits
            # can cross the threshold. No independence of the six pairs assumed.
            power = norm.sf((threshold-bound)/diff)
            rows.append(dict(offset_days=offset, worst_gap_cycles=gap,
                             min_span_kms=bound, grid_min_kms=grid_min, sigma_kms=sigma,
                             threshold_kms=threshold, guaranteed_power=power))
    table = pd.DataFrame(rows)
    table.to_csv(HERE / "velocity.csv", index=False, float_format="%.12g")
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
