"""Profile shape, subscan motion and conditional simulations for two published ridges."""

import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import ndtr

from copies import ROOT, TRACKS, whiten

sys.path.insert(0, str(ROOT.parent / "ridges"))
from read_archive import read

ORD = np.arange(16) - 7.5
U = ORD / 7.5
DQ = U**2 - np.mean(U**2)
NORM = 1 / np.sqrt(2 * np.pi)
INST = 0.85
PANEL = 115


def model(x, p, rate):
    """Swept Gaussian at each integration, with analytic shape derivatives.

    Adjustments are in channels, including half-scan displacement, the
    log of the un-swept width and optional quadratic shift at the edge.
    """
    s = np.exp(p[2])
    c = p[0] + p[1] * U + p[3] * DQ
    signed = rate + p[1] / 7.5 + 2 * p[3] * U / 7.5
    width = np.maximum(abs(signed), 0.05)[:, None]
    lo = (x - c[:, None] - 0.5 * width) / s
    hi = lo + width / s
    m = (ndtr(hi) - ndtr(lo)) / width
    gl = np.exp(-0.5 * lo**2) * NORM
    gh = np.exp(-0.5 * hi**2) * NORM
    dc = (gl - gh) / (s * width)
    dw = ((gl + gh) * 0.5 / s - m) / width * np.sign(signed)[:, None]
    ds = (lo * gl - hi * gh) / width
    deriv = [
        dc,
        dc * U[:, None] + dw / 7.5,
        ds,
        dc * DQ[:, None] + dw * (2 * U[:, None] / 7.5),
    ]
    return m, deriv


def fit(x, y, rate, fixed=False, curve=False, seed=None):
    def objective(p):
        m, jac = model(x, p, rate)
        norm = np.sqrt(np.sum(m * m))
        val = np.sum(y * m) / norm
        dy = (y - val * m / norm) / norm
        return -val, -np.array([np.sum(df * dy) for df in jac])

    bounds = [
        (-20, 20),
        (-24, 24),
        (np.log(0.4), np.log(38)),
        (-14, 14) if curve else (0, 0),
    ]
    if fixed:
        bounds[2] = (np.log(INST), np.log(INST))
    if seed is None:
        seed = [0.0, 0.0, np.log(max(0.95, abs(rate) * 0.35)), 0.0]
    r = minimize(
        objective,
        seed,
        jac=True,
        bounds=bounds,
        method="L-BFGS-B",
        options={"maxiter": 45},
    )
    params = r.x
    m = model(x, params, rate)[0]
    amp = np.sum(y * m) / np.sum(m * m)
    samples = np.sum(y * m, axis=1) / np.sqrt(np.sum(m * m, axis=1))
    return params, -r.fun, m, amp, samples


def inputs(q, power):
    z = whiten(power, block=4096).astype("f8")
    rate = q.slope * q.dt / q.hz
    c = q.bin + rate * ORD
    bins = np.rint(c).astype(int)[:, None] + np.arange(-PANEL, PANEL + 1)
    x = bins - c[:, None]
    y = np.take_along_axis(z, bins, axis=1)
    return z, rate, bins, x, y


def measure(q, power):
    _z, rate, _bins, x, y = inputs(q, power)
    p, score, _m, _amp, samples = fit(x, y, rate)
    _f, score0, _m0, _amp0, _ = fit(x, y, rate, fixed=True, seed=p)
    a, curved, _, _, _ = fit(x, y, rate, curve=True, seed=p)
    metrics = {
        "candidate": q.candidate,
        "scan": q.scan,
        "t": q.mid,
        "offset_hz": q.offset + p[0] * q.hz,
        "slope": q.slope + p[1] * q.hz / (7.5 * q.dt),
        "score": score,
        "narrow_score": score0,
        "sigma_hz": np.exp(p[2]) * q.hz,
        "unswept_fwhm_hz": 2.35482 * np.exp(p[2]) * q.hz,
        "swept_hz": abs(rate + p[1] / 7.5) * q.hz,
        "curvature_hz_s2": 2 * a[3] * q.hz / (7.5 * q.dt) ** 2,
        "quadratic_score": curved,
        "rise_quad": curved**2 - score**2,
        "rise_free": score**2 - score0**2,
        "n_positive": int((samples > 0).sum()),
        "first_half": samples[:8].sum() / np.sqrt(8),
        "second_half": samples[8:].sum() / np.sqrt(8),
        "max_single_fraction": samples.max() / samples.sum(),
        "min_drop_one": (samples.sum() - samples.max()) / np.sqrt(15),
    }
    return metrics, samples


def run():
    frames, _meta = read()
    strength = []
    stats = []
    for q in TRACKS[TRACKS.candidate.isin(["mlc1", "mlc2"])].itertuples():
        m, s = measure(q, frames[q.candidate][q.scan])
        stats.append(m)
        strength.extend(
            {
                "candidate": q.candidate,
                "scan": q.scan,
                "time_bin": j,
                "t": q.mid + ORD[j] * q.dt,
                "score": v,
            }
            for j, v in enumerate(s)
        )
    pd.DataFrame(stats).to_csv(ROOT / "profiles.csv", index=False, float_format="%.9f")
    pd.DataFrame(strength).to_csv(
        ROOT / "profiles_time.csv", index=False, float_format="%.7f"
    )
    print(pd.DataFrame(stats).round(5).to_string(index=False))


if __name__ == "__main__":
    run()
