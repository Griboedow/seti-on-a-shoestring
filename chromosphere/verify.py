"""Numerical checks and post-fit sensitivity diagnostics. No extra search."""

import numpy as np
import pandas as pd

from calcium import CENTRAL, NAMES, U, design, infer, inject, sample, system, weight
from sources import E_P, E_T0, T0, P, gaia, phase


def exact(p, groups):
    rng = np.random.default_rng(907)
    n = len(p)
    truth = np.array([0.02, -0.01, -0.02, 0.04, 0.05, -0.03, 0.01, 0.07])
    trial = (design(p) @ truth)[:, None, :] + rng.uniform(0.8, 1.2, size=(1, 3, len(U)))
    trial += rng.normal(0, 0.1, (n, 3, 1)) + rng.normal(0, 0.0001, (n, 3, 1)) * U
    est, lines = system(p, trial, groups)[:2]
    print("Noise-free max error", np.max(abs(est - truth)))
    assert np.max(np.abs(lines - truth[:, None])) < 1e-12


def direct(p, groups, y):
    # Independent explicit simultaneous fit of 61 per-bin means, transit
    # offsets/slopes, and all eight profiles on the averaged three lines.
    n = len(p)
    loc = np.column_stack([np.ones(len(U)), U / 300])
    x = np.column_stack(
        (
            design(p).reshape(-1, len(NAMES)),
            np.tile(np.eye(len(U)), (n, 1)),
            np.kron(np.eye(n)[:, 1:], loc),
        )
    )
    eta = np.repeat(np.sqrt(weight(groups)), len(U))
    coef = np.linalg.lstsq(x * eta[:, None], eta * y.mean(axis=1).ravel(), rcond=None)[
        0
    ][: len(NAMES)]
    deviation = np.max(np.abs(system(p, y, groups)[0] - coef))
    print("Maximum disagreement with explicit WLS", deviation)
    assert deviation < 1e-12


def checks():
    t, f, _, _ = gaia()
    p = phase(t)
    g = np.cumsum(np.r_[False, np.diff(t) > 1])
    raw, norm = sample(f, p)
    y = raw[:, :, CENTRAL]
    exact(p, g)
    direct(p, g, y)
    base = system(p, y, g)[0]
    records = []
    for k, j in enumerate([0, 2, 5]):
        trial = inject(f, p, norm, k)
        new, _ = sample(trial, p)
        row = infer(p, new[:, :, CENTRAL], g, write=False).iloc[j]
        assert abs(row.estimate - base[j] - 0.05) < 0.001
        records.append(
            {
                "term": NAMES[j],
                "added": 0.05,
                "recovered": row.estimate - base[j],
                "total": row.estimate,
                "test_adjusted": row.adjusted,
                "passes": row.passes,
            }
        )
    print(pd.DataFrame(records).to_string(index=False))
    pd.DataFrame(records).to_csv("injections.csv", index=False, float_format="%.9g")
    checks = []
    for d_t in [-1, 1]:
        for d_p in [-1, 1]:
            phi = ((t - (T0 + d_t * E_T0)) / (P + d_p * E_P)) % 1
            r, _ = sample(f, phi)
            est = system(phi, r[:, :, CENTRAL], g)[0]
            checks.append(
                dict(epoch_sigma=d_t, period_sigma=d_p, **dict(zip(NAMES, est)))
            )
    out = pd.DataFrame(checks)
    print(out.round(5).to_string(index=False))
    out.to_csv("ephemeris.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    checks()
