"""Independent eccentricity stress, conditional on a common star and one orbital plane."""

import numpy as np
import pandas as pd

from propagate import DAY, TAU, miss

# Both arguments are measured from inferior conjunction in the common orbital plane.
ANGLES = TAU * (np.arange(8) + 0.5) / 8
W0 = np.repeat(ANGLES, 8)
W1 = np.tile(ANGLES, 8)


def orbit(theta, peri, e):
    # Return M-f, radius in a, derivatives of M and radius with respect to f.
    u = theta - peri
    b = e / (1 + np.sqrt(1 - e**2))
    t = np.sin(u)
    c = np.cos(u)
    denom = 1 + e * c
    d = -2 * np.arctan2(b * t, 1 + b * c)
    correction = d - e * np.sqrt(1 - e * e) * t / denom
    radius = (1 - e**2) / denom
    rate = radius**2 / np.sqrt(1 - e**2)
    return correction, radius, rate, radius * e * t / denom


def solve(v, e, variable=True, w0=W0, w1=W1):
    """Solve exact Kepler times to the same unwrapped antipodal branch for both planets."""

    def value(key):
        return v[key].to_numpy()[:, None]

    p, q = value("p") * DAY, value("q") * DAY
    l0, l1 = value("l0"), value("l1")
    f = value("travel") * DAY
    t = value("theta")
    c0, r0, _, _ = orbit(0, w0, e)
    c1, r1, _, _ = orbit(0, w1, e)
    ap, aq = p ** (2 / 3), q ** (2 / 3)
    w = ap / (ap + aq)
    # A sufficient monotonicity check for the chosen unwrapped branch.
    deviation = (1 + e) ** 2 / np.sqrt(1 - e**2) - 1
    bound = (p + q) * deviation
    if variable:
        bound += TAU * 1.5 * f * (1 + e) ** 1.5 * e / (1 - e)
    safe = (abs(q - p) > bound).ravel()
    da = np.zeros((len(v), len(w0)))
    for _ in range(12):
        theta = t + da
        m, r, rate, dr = orbit(theta, w0, e)
        n, s, speed, ds = orbit(theta + np.pi, w1, e)
        dep = l0 * r0 + p / TAU * (da + m - c0)
        arr = l1 * r1 + q / TAU * (da + n - c1)
        if variable:
            h = w * r + (1 - w) * s
            dt = f * (h**1.5 - 1)
            slope = 1.5 * f * np.sqrt(h) * (w * dr + (1 - w) * ds)
        else:
            dt = slope = 0.0
        resid = arr - dep - dt
        if not safe.any() or np.max(abs(resid[safe])) < 1e-6:
            break
        denom = (q * speed - p * rate) / TAU - slope
        da[safe] -= resid[safe] / denom[safe]
    assert not safe.any() or np.max(abs(resid[safe])) < 1e-6
    departure = dep - l0 * r * np.cos(theta)
    arrival = arr + l1 * s * np.cos(theta)
    return departure, arrival, safe


def stress(x):
    x = x[x.early].copy()
    output = []
    for head in range(0, len(x), 1024):
        v = x.iloc[head : head + 1024]
        records = {"direction": v.direction.to_numpy(), "quarter": v.quarter.to_numpy()}
        for name, e, variable in [
            ("e001", 0.001, True),
            ("e01", 0.01, True),
            ("angle01", 0.01, False),
        ]:
            d, a, safe = solve(v, e, variable)
            flight = v.travel.to_numpy()[:, None] * DAY
            loss = miss(d, a, flight)
            records[name + "_miss"] = np.where(safe, loss.mean(axis=1), np.nan)
            records[name + "_aligned"] = np.where(
                safe, loss[:, W0 == W1].mean(axis=1), np.nan
            )
            records[name + "_shift"] = np.where(
                safe, np.median(np.maximum(abs(a), abs(d)), axis=1), np.nan
            )
        output.append(pd.DataFrame(records, index=v.index))
    q = pd.concat(output)
    return q
