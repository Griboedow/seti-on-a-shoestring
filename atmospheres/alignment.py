"""Audit the unexpectedly high rank of the nominal three-way alignment.

The rank statistic was chosen after seeing the local diagnostics. The scans
below measure its instability across reductions and its noise distribution.
"""
import numpy as np
import pandas as pd

from signals import columns, covariance, fit, select, spectra
from visits import atmospheric_fit, visit_rows, visits

SHIFTS = 1. + np.arange(-60, 61) / 1000.
ZERO = int(np.argmin(abs(SHIFTS - 1.)))
N = 50000


def scan(rows, region):
    f = [fit(rows, region, stretch=s) for s in SHIFTS]
    return np.array([a.z for a in f]), np.stack([a.weights / a.error for a in f], axis=1)


def fresh_scan(tab, pipeline):
    curves = []
    for visit in ["C2", "C3"]:
        rows = visit_rows(tab, pipeline, visit)
        curves.append([atmospheric_fit(rows, stretch=s) for s in SHIFTS])
    coefs = np.array([[a.coef for a in f] for f in curves])
    errors = np.array([[a.error for a in f] for f in curves])
    return np.sum(coefs / errors**2, axis=0) / np.sqrt(np.sum(errors**-2, axis=0))


def main():
    data = spectra()
    tab = visits()
    z, weights, rows = {}, {}, {}
    for region, det in [("near", "NRS1"), ("blue", "MIRI"), ("red", "MIRI")]:
        for pipeline in data.loc[data.detector == det, "pipeline"].unique():
            k = region, pipeline
            rows[k] = select(data, region, pipeline)
            z[k], weights[k] = scan(rows[k], region)
    for p in ["Eureka", "exoTEDRF"]:
        z["held", p] = fresh_scan(tab, p)
    tests = []
    for (a, near), short in z.items():
        if a not in ["near", "held"]:
            continue
        for (b, mir), blue in z.items():
            if b != "blue":
                continue
            weakest = np.minimum.reduce([short, blue, z["red", mir]])
            tests.append(dict(epoch=a, nrs1=near, miri=mir, rank=1+int(np.sum(weakest > weakest[ZERO])),
                              nominal_min_z=weakest[ZERO], max_min_z=weakest.max(),
                              best_stretch=SHIFTS[np.argmax(weakest)]))
    df = pd.DataFrame(tests)
    df.to_csv("alignment_ranks.csv", index=False, float_format="%.9g")
    print(df.groupby(["epoch", "nrs1"]).agg(best_rank=("rank", "min"), median_rank=("rank", "median"),
                                             ranked_first=("rank", lambda a: sum(a == 1))).to_string())
    keys = [("near", "exoTEDRF"), ("blue", "JExoRES"), ("red", "JExoRES")]
    observed = np.min([z[k][ZERO] for k in keys])
    nx, _, _, ne = columns(rows[keys[0]])
    mx, _, _, me = columns(pd.concat([rows[k] for k in keys[1:]]))
    n_blue = len(rows[keys[1]])
    controls = []
    rng = np.random.default_rng(85137)
    for corr in (0., .5):
        a = np.linalg.cholesky(covariance(nx, ne, corr))
        b = np.linalg.cholesky(covariance(mx, me, corr))
        fixed, anywhere, rank_one = 0, 0, 0
        for start in range(0, N, 1000):
            count = min(1000, N - start)
            near = rng.standard_normal((count, len(nx))) @ a.T
            mir = rng.standard_normal((count, len(mx))) @ b.T
            minimum = np.minimum.reduce([near @ weights[keys[0]], mir[:, :n_blue] @ weights[keys[1]],
                                         mir[:, n_blue:] @ weights[keys[2]]])
            fixed += int(np.sum(minimum[:, ZERO] >= observed))
            anywhere += int(np.sum(minimum.max(axis=1) >= observed))
            rank_one += int(np.sum(np.argmax(minimum, axis=1) == ZERO))
        controls.append(dict(noise_corr=corr, draws=N, min_z=observed, p_fixed_all_zero=(fixed+1)/(N+1),
                             p_best_any_shift=(anywhere+1)/(N+1), rank_one_rate=rank_one/N))
    pd.DataFrame(controls).to_csv("alignment_null.csv", index=False, float_format="%.9g")
    print(pd.DataFrame(controls).round(5).to_string(index=False))


if __name__ == "__main__":
    main()
