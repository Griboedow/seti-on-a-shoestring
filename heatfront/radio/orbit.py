"""Conservative bounds over all phases of each VLASS tile."""
from astropy.coordinates import get_body_barycentric
from astropy.constants import c
from astropy.time import Time
import astropy.units as u
import numpy as np
import pandas as pd

from measure import LOC
from retrieve import ROOT

EPOCH = ROOT.parents[1] / "epoch"


def bjd(iso):
    t = Time(list(iso), format="isot", scale="utc")
    delta = get_body_barycentric("earth", t).dot(LOC.cartesian)/c
    return t.tdb.jd + delta.to_value(u.day)


def cos_limits(rows, times):
    phase = (times[None, :, :] - rows.epoch.to_numpy()[:, None, None])
    phase /= rows.period.to_numpy()[:, None, None]
    phase -= rows.combined_W2.to_numpy()[:, None, None]
    start, end = phase[..., 0], phase[..., 1]
    near = start % 1
    far = near + (end-start)
    values = np.cos(2*np.pi*phase)
    lo, hi = values.min(axis=-1), values.max(axis=-1)
    lo[np.ceil(start-.5) <= end-.5] = -1.
    hi[np.ceil(start) <= end] = 1.
    return near, far, lo, hi


def feasible(lo, hi, lower, upper):
    """Does B >= C >= 0 exist for F_i = B + C cos(phase_i)?

    Requiring max(C, lower_i - C*hi_i) <= min(upper_j - C*lo_j)
    gives upper and lower bounds on C for every ordered pair.
    """
    factor = hi[:, :, None] - lo[:, None, :]
    offset = lower[:, None] - upper[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        slope = offset / factor
        cmin = np.where(factor > 0, slope, 0).max(axis=(1, 2))
        cmax = np.where(factor < 0, slope, np.inf).min(axis=(1, 2))
        cmax = np.minimum(cmax, (upper/(1 + lo)).min(axis=1))
    impossible = np.any((factor == 0) & (offset > 0), axis=(1, 2))
    return (cmin <= cmax) & ~impossible, cmin, cmax


def intervals(peaks, calibration=.1, errors=4.):
    y = peaks.peak.to_numpy()
    e = errors*peaks.noise.to_numpy()
    return np.maximum(0., y-e)/(1+calibration), (y+e)/(1-calibration)


def clocks():
    f = pd.read_csv(EPOCH / "fits.csv")
    f = f[(f.band == "rv") & ~f.elliptic]
    draws = pd.read_csv(EPOCH / "rv.csv.gz")
    draws = draws[draws.converged & draws.enough_scans]
    return (f[f["mode"] == "joint"], draws,
            f[f["mode"] == "ground"], f[f["mode"] == "gaia"])


def run():
    data = pd.read_csv(ROOT / "peaks.csv").set_index("map")
    ql = data.loc[["ql1", "ql2", "ql3", "ql4"]]
    se = data.loc[["ql1", "se2", "se3", "ql4"]]
    times = np.stack((bjd(ql.start_utc), bjd(ql.end_utc)), axis=1)
    central, draws, ground, gaia = clocks()
    start, end, lo, hi = cos_limits(central, times)
    _, _, dlo, dhi = cos_limits(draws, times)
    lower, upper = intervals(ql)
    ratios = np.minimum(1, (1+dlo)/(1+dhi[:, :1]))
    with np.errstate(divide="ignore"):
        upper_ratios = np.maximum(1, (1+dhi)/(1+dlo[:, :1]))
    forecasts = []
    for j in range(4):
        row = dict(map=ql.index[j], start_bjd=times[j, 0], end_bjd=times[j, 1],
                   start=start[0, j], end=end[0, j], min_cos=lo[0, j], max_cos=hi[0, j],
                   measured_low=lower[j], measured_high=upper[j])
        if j:
            rlo = np.quantile(ratios[:, j], .005)
            rhi = np.quantile(upper_ratios[:, j], .995)
            row.update(ratio_min=rlo, ratio_max=rhi, no_first_clock=np.quantile((1+dlo[:, j])/2, .005),
                       predicted_low=lower[0]*rlo, predicted_high=upper[0]*rhi,
                       first_fraction=upper[j]/(lower[0]*rlo) if rlo > 0 else None)
        forecasts.append(row)

    checks = []
    for label, series, calibration, n in [
        ("QL", ql, .10, 4), ("SE", se, .10, 4),
        ("larger_errors", ql, .20, 5), ("smaller_errors", ql, .05, 2),
        ("no_errors", ql, 0., 0),
    ]:
        lower, upper = intervals(series, calibration, n)
        for clock, frame in (("joint", central), ("draws", draws), ("ground", ground), ("gaia", gaia)):
            _, _, l, h = cos_limits(frame, times)
            ok, _, _ = feasible(l, h, lower, upper)
            checks.append(dict(reduction=label, calibration=calibration, noise=n, clock=clock,
                               possible=int(ok.sum()), total=len(frame)))
    for name, result in [("orbit", forecasts), ("joint", checks)]:
        table = pd.DataFrame(result)
        print(table.to_string(index=False))
        table.to_csv(ROOT / f"{name}.csv", index=False, float_format="%.13g")


if __name__ == "__main__":
    run()
