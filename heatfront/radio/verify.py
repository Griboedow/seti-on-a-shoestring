"""Offline cross-checks of the archived infrared-to-radio results."""
import numpy as np
import pandas as pd
from scipy.optimize import linprog

from orbit import clocks, cos_limits, feasible, intervals
from retrieve import ROOT, SCRATCH


def verify_intervals():
    orbit = pd.read_csv(ROOT / "orbit.csv")
    times = orbit[["start_bjd", "end_bjd"]].to_numpy()
    central, draws, _, _ = clocks()
    # Numeric phase grid, including the branch that crosses one cycle.
    phase = np.linspace(orbit.start, orbit.end, 4097)
    values = np.cos(2*np.pi*phase)
    np.testing.assert_allclose(values.min(axis=0), orbit.min_cos, atol=1e-7)
    np.testing.assert_allclose(values.max(axis=0), orbit.max_cos, atol=1e-7)
    low = orbit.measured_low.to_numpy()
    high = orbit.measured_high.to_numpy()
    assert np.all(5+4.2*orbit.max_cos >= low) and np.all(5+4.2*orbit.min_cos <= high)
    assert np.all((low[1:] <= 1.8) & (high[1:] >= 1.8))
    # Independently solve the joint feasibility problem on a subsample.
    peaks = pd.read_csv(ROOT / "peaks.csv").iloc[:4]
    _, _, lo, hi = cos_limits(draws.iloc[::61], times)
    for calibration, noise in ((.05, 2.), (.10, 4.), (0., 0.)):
        low, high = intervals(peaks, calibration, noise)
        ok, _, _ = feasible(lo, hi, low, high)
        for l, h, expected in zip(lo, hi, ok):
            a = [[1., x] for x in l] + [[-1., -x] for x in h] + [[-1., 1.]]
            result = linprog([1., 0.], A_ub=a, b_ub=np.r_[high, -low, 0.])
            assert result.success == expected
    # Compare the central model, recomputed from full-precision times saved
    # to about 0.09 seconds, with analytic results saved by orbit.py.
    _, _, lo, hi = cos_limits(central, times)
    np.testing.assert_allclose(lo[0], orbit.min_cos, atol=2e-5)
    np.testing.assert_allclose(hi[0], orbit.max_cos, atol=2e-5)


def verify_measurements():
    peaks = pd.read_csv(ROOT / "peaks.csv")
    assert len(peaks) == 6 and peaks.min_gain50.min() > .90
    low = pd.read_csv(ROOT / "low.csv")
    np.testing.assert_allclose(low.predicted, .5*(low.MHz/3000)**(-.7))
    assert np.all(low.steep_hits == low.blanks)
    assert np.all(low.upper4 < low.predicted)
    assert np.all(low.upper > .5)
    iv = pd.read_csv(ROOT / "iv.csv")
    assert np.all(abs(iv[iv.stokes == "V"].snr) < 5)
    obs = pd.read_csv(ROOT / "pointings.csv")
    assert len(obs) == obs.obs.nunique() == 4
    if all((SCRATCH / f"{name}.fits").exists() for name in peaks["map"]):
        from measure import Map
        for row in peaks.itertuples():
            m = Map(row.map)
            data, east, north = m.samples(m.x, m.y)
            model = np.column_stack((m.beam(east, north), np.ones(len(data))))
            peak = np.linalg.lstsq(model, data, rcond=None)[0][0]
            np.testing.assert_allclose(peak, row.peak, atol=1e-6)


if __name__ == "__main__":
    verify_intervals()
    verify_measurements()
    print("Radio checks passed.")
