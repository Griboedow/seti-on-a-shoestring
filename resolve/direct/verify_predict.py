"""Recompute the forecast tables independently, using geocentric timestamps.

Projection uses orthogonalized trial waves with a nonnegative amplitude.
Dates are roots of the phase differences and orbital sines on fine grids.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.constants import c
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
METHODS = ["constant", "double", "orbit", "seasonal"]
iers.conf.auto_download = False


def timing():
    scans = pd.read_csv(BASE/"floor/target.csv").set_index("scan_id")
    t = Time(scans.mjd, format="mjd", scale="utc")
    earth = get_body_barycentric("earth", t)
    direction = SkyCoord(91.37515254236, 60.81940106397, unit="deg").cartesian
    scans["bjd"] = t.tdb.jd + (earth.dot(direction)/c).to_value("day")
    fits = pd.read_csv(BASE/"epoch/fits.csv")
    f = 1/fits.query("mode == 'joint' and band == 'rv' and elliptic == False").period.item()
    clocks = pd.read_csv(BASE/"pair/clock/clocks.csv")
    clocks = clocks.query("family=='orbit' or (family=='annual' and offset==-2)")
    freq = np.array([f, f-2/365.25])
    np.testing.assert_allclose(freq, clocks.frequency, rtol=2e-12)

    def phases(jd):
        return 2*np.pi*np.multiply.outer(jd-scans.bjd.min(), freq)-clocks.peak_rad.to_numpy()

    return scans.bjd, phases


def dates(phases):
    def roots(fun, grid):
        val = fun(grid)
        return [brentq(fun, a, b) for a, b, good in
                zip(grid[:-1], grid[1:], val[:-1]*val[1:] < 0) if good]

    lo, hi = Time(["2027-01-01", "2028-01-01"], scale="tdb").jd
    def lag(t):
        return np.diff(phases(t), axis=-1)[..., 0]

    events = roots(lambda t: np.sin(lag(t)), np.arange(lo, hi+1))
    events = [t for t in events if np.cos(lag(t)) < 0]
    saved = pd.read_csv(HERE/"opposition.csv")
    assert len(events) == len(saved)
    for t, r in zip(events, saved.itertuples()):
        zeros = roots(lambda u: np.sin(phases(u)[..., 0]), np.linspace(t-.2, t+.2, 51))
        peak = min((z for z in zeros if np.cos(phases(z)[0]) > 0), key=lambda z: abs(t-z))
        # The saved Julian days are rounded to 1e-7 day, the ISO strings to 1 ms.
        assert max(abs(peak-r.peak_bjd), abs(t-r.opposition_bjd)) < 5.2e-8
        assert abs(Time(r.peak_tdb, scale="tdb").jd-peak)*86400 < .001
        a, b = np.cos(phases(peak))
        np.testing.assert_allclose([r.orbit, r.seasonal, r.contrast], [a, b, .0047*(a-b)], atol=1e-10)
    print("Verified", len(events), "oppositions and nearest orbital peaks.")


def errors(x, y, labels, omit=-1):
    """Residualize both templates against the training double wave."""
    for v in sorted(set(labels)-{omit}):
        test = labels == v
        train = (~test) & (labels != omit)
        base = x[:, :2]
        operator = np.linalg.solve(base[train].T @ base[train], base[train].T)
        pure = x[:, 2:] - base @ (operator @ x[train, 2:])
        amp = (pure[train].T @ y[train]) / (pure[train]**2).sum(0)[:, None]
        resid = y[test] - (base[test] @ operator) @ y[train]
        terms = [y[test], resid] + [
            resid - pure[test, k, None]*np.clip(amp[k], 0, None) for k in [0, 1]]
        yield np.array([np.sum(a*a, axis=0) for a in terms])


def wins(total):
    return [np.all(total[i] < np.delete(total, i, axis=0), axis=0) for i in [2, 3]]


def check(name, d, flux, times, phases):
    v = d.visit.to_numpy()
    visits, index = np.unique(v, return_inverse=True)
    u = phases(times[d.scan_id].to_numpy())
    # The unshifted second harmonic spans the same nuisance subspace.
    a = 4*np.pi*d.phase.to_numpy()
    x = pd.DataFrame(np.column_stack([np.sin(a), np.cos(a), np.cos(u)]))
    x = (x - x.groupby(v).transform("mean")).to_numpy()
    y = (d[flux]/d.groupby("visit")[flux].transform("mean")-1).to_numpy()[:, None]
    fold = pd.read_csv(HERE/"predictions.csv").query("data == @name").sort_values("visit")
    np.testing.assert_array_equal(fold.visit, visits)
    np.testing.assert_array_equal(fold.scans, np.bincount(index))
    sep = np.bincount(index, (x[:, 2]-x[:, 3])**2)
    np.testing.assert_allclose(sep, fold.separation, atol=1e-8)
    losses = np.array(list(errors(x, y, v)))[:, :, 0]
    np.testing.assert_allclose(losses, fold[METHODS], atol=2e-11)
    delete = pd.read_csv(HERE/"deletions.csv").query("data == @name").set_index("omit")
    assert sorted(delete.index) == [-1, *visits]
    for omit, row in delete.iterrows():
        totals = sum(errors(x, y, v, omit))[:, 0]
        np.testing.assert_allclose(totals, row[METHODS].to_numpy(float), atol=2e-11)
        assert wins(totals) == [row.orbit_win, row.seasonal_win]
    print(name, "orbit beats seasonal in", (losses[:, 2] < losses[:, 3]).sum(),
          "visits, orbit fails on deletions", list(delete.index[~delete.orbit_win]))
    recovery = pd.read_csv(HERE/"recovery.csv").query("data == @name").set_index("signal")
    signs = np.random.default_rng(1817).choice([-1, 1], (len(visits), 4096))
    for label, signal in zip(["neither", "orbit", "seasonal"], [0, x[:, [2]], x[:, [3]]]):
        simulated = y * signs[index] + .0047 * signal
        first, second = wins(sum(errors(x, simulated, v)))
        expected = [name, 4096, first.sum(), second.sum(), (~(first | second)).sum()]
        assert expected == list(recovery.loc[label])


if __name__ == "__main__":
    times, phases = timing()
    dates(phases)
    target = pd.read_csv(HERE/"target.csv")
    for name, radius, flux in [("primary", 3.5, "surface"), ("catalog", 3.5, "catalog"),
                               ("small", 2., "surface")]:
        check(name, target[target.filled & (target.radius == radius)], flux, times, phases)
    print("Verified all nine 4,096-draw recovery summaries.")
