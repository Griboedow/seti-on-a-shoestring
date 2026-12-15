"""Propagate transit timing offsets, light travel and formal linear ephemeris errors."""

import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri

from inputs import QUARTERS, catalogs, early_timings, save

LC = 29.4244
DAY = 1440.0
TAU = 2 * np.pi
Z = ndtri((np.arange(128) + 0.5) / 128.0)


def flight(p, q):
    return 0.5 * ((p ** (2 / 3) + q ** (2 / 3)) * 0.5) ** 1.5


def opportunities(s):
    """Match the two events to one nominal quarter, before data masks."""
    h = []
    for i, r in enumerate(s.itertuples()):
        for quarter, (start, end) in enumerate(QUARTERS):
            first = int(np.ceil((start - r.launch) / r.synodic))
            last = int(np.floor((end - r.travel - r.launch) / r.synodic))
            for n in range(first, last + 1):
                h.append((i, quarter, r.launch + n * r.synodic))
    x = pd.DataFrame(h, columns=["direction", "quarter", "departure"]).join(
        s, on="direction"
    )
    x["arrival"] = x.departure + x.travel
    x["early"] = x.quarter <= 8
    phase = (x.departure - x.t0) / x.p
    check = (x.arrival - x.t1) / x.q - phase - 0.5
    assert np.abs(check - np.rint(check)).max() < 1.0e-8
    x["theta"] = TAU * (phase % 1)
    x["a"] = x.q / (x.q - x.p)
    x["b"] = -x.p / (x.q - x.p)
    assert np.allclose(x.a + x.b, 1)
    return x


def miss(first, second, travel):
    """Exact common-origin grid integral for a pair of impulses, times in minutes."""
    x, y = first / LC, second / LC
    r = (travel / LC) % 1.0
    left = np.maximum(-0.5, -1.5 - x)
    right = np.minimum(0.5, 1.5 - x)
    lo = np.maximum(-0.5, -1.5 - y) - r
    hi = np.minimum(0.5, 1.5 - y) - r
    hit = sum(
        np.maximum(0, np.minimum(right, hi + k) - np.maximum(left, lo + k))
        for k in (0.0, 1.0)
    )
    return np.clip(1.0 - hit, 0, 1)


def noise_miss(sigma, flight_minutes):
    out = np.empty_like(sigma)
    for start in range(0, len(sigma), 4096):
        sl = slice(start, start + 4096)
        shift = sigma[sl, None] * Z
        out[sl] = miss(shift, shift, flight_minutes[sl, None]).mean(axis=1)
    return out


def formal(x, d):
    stars = d.set_index("kepoi_name")
    for suffix, label in [("0", "src"), ("1", "dst")]:
        t = stars.loc[x[label]]
        for k, field in [
            ("l", "light"),
            ("ep", "koi_period_err1"),
            ("et", "koi_time0bk_err1"),
        ]:
            x[k + suffix] = t[field].to_numpy()
    a, b, p, q = x.a, x.b, x.p, x.q
    launch = a * x.l0 + b * x.l1
    x["light_departure"] = launch - x.l0 * np.cos(x.theta)
    x["light_arrival"] = launch + x.l1 * np.cos(x.theta)
    x["light_differential"] = x.light_arrival - x.light_departure
    x["light_max"] = np.maximum(x.light_departure.abs(), x.light_arrival.abs())
    n = (x.departure - x.t0) / p
    m = (x.arrival - x.t1) / q
    den = p ** (2 / 3) + q ** (2 / 3)
    dp = x.travel * p ** (-1 / 3) / den
    dq = x.travel * q ** (-1 / 3) / den
    sigmas = []
    anticor = []
    box = []
    for endpoint, light in [(0, x.light_departure), (1, x.light_arrival)]:
        u = a * x.et0
        v = (a * n + (endpoint - b) * dp) * x.ep0
        w = b * x.et1
        z = (b * m + (endpoint - b) * dq) * x.ep1
        diag = u * u + v * v + w * w + z * z
        sigmas.append(DAY * np.sqrt(diag))
        anticor.append(DAY * np.sqrt(diag - 1.8 * (u * v + w * z)))
        box.append(light.abs() + 2 * DAY * (u.abs() + v.abs() + w.abs() + z.abs()))
    x["catalog_sigma"] = np.maximum(*sigmas)
    x["catalog_anticorrelation"] = np.maximum(*anticor)
    x["catalog_box"] = np.maximum(*box)
    x["duration_sigma"] = DAY * np.hypot(dp * x.ep0, dq * x.ep1)
    x["catalog_ok"] = x.catalog_box <= LC
    f = x.travel.to_numpy() * DAY
    for name in ["catalog_sigma", "catalog_anticorrelation"]:
        x[name + "_noise_miss"] = noise_miss(x[name].to_numpy(), f)
    return x


def train(d, t):
    """Clean by table flags, and screen KOI cycle aliases without fitting the schedule."""
    result = {}
    summary = []
    seen = {name: h for name, h in t.groupby("kepoi_name")}
    for row in d.itertuples():
        k = row.kepoi_name
        state = "missing"
        floor = typ = np.nan
        n = ng = 0
        if k in seen:
            g = seen[k].sort_values("N")
            q = g[g.good]
            n, ng = len(g), len(q)
            if (g.N - g.n).nunique() != 1 or abs(
                g.Per.iloc[0] / row.koi_period - 1
            ) > 0.005:
                state = "cycle mismatch"
            elif ng < 8:
                state = "few epochs"
            else:
                state = "usable"
                a = q.n.to_numpy()
                y = q.residual.to_numpy()
                error = q.err.to_numpy()
                diff = np.diff(y)[np.diff(a) == 1]
                typ = np.median(error)
                floor = 0.8 * typ
                if len(diff) >= 6:
                    floor = max(
                        floor,
                        1.4826 * np.median(np.abs(diff - np.median(diff))) / np.sqrt(2),
                    )
                result[k] = (a, y, np.maximum(error, floor))
        summary.append(
            {
                "kepoi_name": k,
                "kic": row.kepid,
                "planet": row.kepler_name,
                "state": state,
                "n": n,
                "n_clean": ng,
                "median_error_min": typ,
                "error_floor_min": floor,
            }
        )
    summary = pd.DataFrame(summary)
    save(summary, "planets.csv")
    print(summary.state.value_counts())
    return result


def line(x, y, e):
    # Local slope in minutes per orbital cycle. The weights also propagate the
    # measurement errors, excluding the unknown covariance between transit epochs.
    w = 1 / e**2
    mx = np.sum(w * x, axis=1, keepdims=True) / w.sum(axis=1, keepdims=True)
    s = w * (x - mx) / (w * (x - mx) ** 2).sum(axis=1, keepdims=True)
    l = w / w.sum(axis=1, keepdims=True) - mx * s
    a = (l * y).sum(axis=1)
    b = (s * y).sum(axis=1)
    sigma = np.sqrt(((l * e) ** 2).sum(axis=1))
    redchi = (((y - a[:, None] - b[:, None] * x) / e) ** 2).sum(axis=1) / (
        x.shape[1] - 2
    )
    return a, b, sigma, sigma * np.sqrt(np.maximum(1, redchi))


def interpolate(table, cycles):
    n, y, error = table
    i = np.clip(np.searchsorted(n, cycles), 1, len(n) - 1)
    span = n[i] - n[i - 1]
    frac = (cycles - n[i - 1]) / span
    ok = (frac >= 0) & (frac <= 1) & (n[i] - cycles <= 2.5) & (cycles - n[i - 1] <= 2.5)
    raw = (1 - frac) * y[i - 1] + frac * y[i]
    es = np.hypot((1 - frac) * error[i - 1], frac * error[i])
    # Exactly eight nearest epochs. Ties are resolved by the earlier observation.
    k = i[:, None] + np.arange(-8, 8)
    keep = (k >= 0) & (k < len(n))
    k = np.clip(k, 0, len(n) - 1)
    distance = np.where(keep, abs(n[k] - cycles[:, None]), np.inf)
    near = np.take_along_axis(
        k, np.argsort(distance, axis=1, kind="stable")[:, :8], axis=1
    )
    near.sort(axis=1)
    x = n[near] - cycles[:, None]
    obs = y[near]
    e = error[near]
    smooth, slope, noise, uncertainty = line(x, obs, e)
    split = [line(x[:, j::2], obs[:, j::2], e[:, j::2]) for j in [0, 1]]
    even, odd = split[0][0], split[1][0]
    return pd.DataFrame(
        {
            "supported": ok,
            "raw": raw,
            "raw_error": es,
            "smooth": smooth,
            "slope": slope,
            "smooth_error": noise,
            "inflated": uncertainty,
            "even": even,
            "odd": odd,
            "err_even": split[0][2],
            "err_odd": split[1][2],
            "before": n[i - 1],
            "after": n[i],
            "left": y[i - 1],
            "right": y[i],
        }
    )


def estimate(x, library):
    z = x.loc[x.early & x.src.isin(library) & x.dst.isin(library)].copy()
    for label, time, t0, p, suffix in [
        ("src", "departure", "t0", "p", "0"),
        ("dst", "arrival", "t1", "q", "1"),
    ]:
        pieces = []
        for name, g in z.groupby(label):
            cycles = ((g[time] - g[t0]) / g[p]).to_numpy()
            df = interpolate(library[name], cycles)
            df.index = g.index
            pieces.append(df)
        z = z.join(pd.concat(pieces).add_suffix(suffix))
    z = z[z.supported0 & z.supported1].copy()
    f = z.travel * DAY
    for method in ["smooth", "raw", "even", "odd"]:
        shift = z.a * z[method + "0"] + z.b * z[method + "1"]
        dep = shift + z.light_departure
        arr = shift + z.light_arrival
        z[method + "_departure"] = dep
        z[method + "_arrival"] = arr
        z[method + "_max"] = np.maximum(abs(dep), abs(arr))
        z[method + "_miss"] = miss(dep, arr, f)
        if method in ("smooth", "raw"):
            sigma = np.hypot(z.a * z[method + "_error0"], z.b * z[method + "_error1"])
            z[method + "_sigma"] = sigma
            z[method + "_noise_miss"] = noise_miss(sigma.to_numpy(), f.to_numpy())
    error = np.hypot(z.a * z.inflated0, z.b * z.inflated1)
    z["safe"] = (
        (z.smooth_max + 2 * error <= LC) & (z.even_max <= LC) & (z.odd_max <= LC)
    )
    z["split_miss"] = (
        (z.even_max >= 2 * LC)
        & (z.odd_max >= 2 * LC)
        & (z.odd_departure * z.even_departure > 0)
    )
    e1 = np.hypot(z.a * z.err_even0, z.b * z.err_even1)
    e2 = np.hypot(z.a * z.err_odd0, z.b * z.err_odd1)
    upper = 2 * LC - np.maximum(z.light_departure, z.light_arrival)
    lower = -2 * LC - np.minimum(z.light_departure, z.light_arrival)
    z["split_noise_miss"] = ndtr(-upper / e1) * ndtr(-upper / e2) + ndtr(
        lower / e1
    ) * ndtr(lower / e2)
    z["smooth_miss_no_light"] = miss(
        z.smooth_departure - z.light_departure, z.smooth_arrival - z.light_arrival, f
    )
    # Sensitivity only. The local timing derivative need not measure the orbital radius.
    p = z.p + z.slope0 / DAY
    q = z.q + z.slope1 / DAY
    change = DAY * (flight(p, q) - z.travel)
    a = q / (q - p)
    b = -p / (q - p)
    departure = a * (z.smooth0 + z.l0) + b * (z.smooth1 + z.l1 - change)
    phase = z.theta + TAU * (departure - z.smooth0 - z.l0) / (DAY * p)
    z["duration_change"] = change
    z["sloped_departure"] = departure - z.l0 * np.cos(phase)
    z["sloped_arrival"] = departure + change + z.l1 * np.cos(phase)
    z["sloped_miss"] = miss(z.sloped_departure, z.sloped_arrival, f)
    return z


def compute():
    d, s = catalogs()
    t = early_timings(d)
    x = formal(opportunities(s), d)
    library = train(d, t)
    z = estimate(x, library)
    print("Supported trips", len(z), "directions", z.direction.nunique())
    return s, x, z, library
