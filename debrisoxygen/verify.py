"""Numerical checks of common-history inequality, interleaved sinks and tables."""
import numpy as np
import pandas as pd

from budget import capacity, exponent, first_possible
from checks import grid


def physical_history():
    rng = np.random.default_rng(977)
    spread = 0.
    for i in range(2048):
        tau = rng.uniform(.32, 3., 6)
        t = rng.uniform(.01, 3.)
        a = rng.uniform(.001, .5, 5)
        coef = exponent(tau)
        exact = capacity(a, coef, t)
        loose = capacity(a, coef, t, separate=True)
        assert exact <= loose + 1e-10
        spread = max(spread, loose-exact)
        ages = rng.uniform(0, t*tau[1], 40)
        weight = rng.exponential(size=len(ages))
        discrete = np.exp(-ages[:, None] / tau).T @ weight
        constant = -tau*np.expm1(-t*tau[1]/tau)
        for h in [discrete, constant]:
            assert np.sum(a*h[0]/h[1:]) <= exact + 1e-10
        burst = np.exp(-t*tau[1]/tau)
        np.testing.assert_allclose(max(a.sum(), (a*burst[0]/burst[1:]).sum()), exact)
        first = first_possible(a, coef)
        if np.isnan(first):
            assert capacity(a, coef, 10) < 1
        elif first > 0:
            assert capacity(a, coef, .99999*first) < 1
            np.testing.assert_allclose(capacity(a, coef, first), 1)
    assert spread > .01


def audit():
    data = pd.read_csv("primary.csv")
    fits = pd.read_csv("comparisons.csv")
    cover = pd.read_csv("coverage.csv")
    assert len(data) == 17 and set(data.id) == set(cover.id)
    assert cover.carbon.value_counts().to_dict() == dict(missing=9, measured=4, limit=4)
    assert (cover.grids == 2).sum() == 7
    assert data.budget1.is_monotonic_increasing and not fits.robust.any()
    assert pd.read_csv("forecast.csv").id.tolist() == [237]
    for i in (0, 1):
        func = grid(i)
        assert np.isnan(func([8., 15500., -10])).all()
        assert np.isnan(func([8., 10000., -6.5])).all()
    for col in ("budget0", "budget025", "budget1", "budget3"):
        assert (fits[col] > 0).all()
        dry = fits[~fits.with_C].set_index(["id", "model"])[col]
        carbon = fits[fits.with_C].set_index(["id", "model"])[col]
        assert (carbon > dry.loc[carbon.index]).all()
    assert (np.diff(fits[["budget0", "budget025", "budget1", "budget3"]], axis=1) >= 0).all()
    assert (fits.budget1 <= fits.separate + 1e-10).all()
    assert (fits.budget1 <= fits.stress + 1e-10).all()
    for c in ["O", "C", "Mg", "Si", "Ca", "Fe"]:
        a = fits.pivot(index=["id", "with_C"], columns="model", values="years_"+c).dropna()
        assert len(a) > 0
        np.testing.assert_allclose(a.legacy, a.ov1, rtol=2e-6)


if __name__ == "__main__":
    physical_history()
    audit()
    print("Verified 2,048 mixtures and table coverage, bounds and timescale agreement.")
