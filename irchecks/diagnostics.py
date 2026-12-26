"""Exploratory checks for the two cases highlighted in findings.md."""
from itertools import permutations

import numpy as np
import pandas as pd

from checks import ROOT, HERE, Series, data, rms


def exact_rank(half, test, params, observed):
    """Enumerate both groups jointly. The identity ordering is included."""
    first = np.flatnonzero(half.direction)
    second = np.flatnonzero(~half.direction)
    p = np.array(list(permutations(second)))
    order = np.empty((len(p), len(half.t)), dtype=int)
    order[:, second] = p
    count, total = 0, 0
    for left in permutations(first):
        order[:, first] = left
        count += np.sum(half.evaluate(test, params, order) >= observed - 1e-12)
        total += len(order)
    return count, total


def alternate(name, d):
    if name == "C19.8":
        v = pd.concat([pd.read_csv(ROOT / "switching" / f"{half}_visits.csv")
                       for half in ("early", "late")])
        v = v[(v.field == "C19") & (v.slot == 8)].sort_values("mjd")
        label = "no_field_correction"
        x, y = v.f1 * v.correction1, v.f2 * v.correction2
        scale = np.median(x[d < 58474])
    else:
        fits = pd.read_csv(ROOT / "magnetic/band_fits.csv")
        v = fits[(fits.run == "neo") & (fits.band == 2) & fits.usable
                 & (fits.sat == 0) & (fits.name == name)].sort_values("mjd")
        label = "no_amplitude_correction"
        x, y = v.amp, v["mean"]
        scale = np.median(y[d < 58474])
    np.testing.assert_array_equal(v.mjd.to_numpy(), d)
    return label, x.to_numpy()/scale, y.to_numpy()/np.median(y[d < 58474])


def run():
    rows = []
    for group, name, d, x, y in data():
        if name not in ("C19.8", "V1043 Cen"):
            continue
        test = "orbit" if group == "binary" else "exchange"
        t = (d - d[0])/365.25
        direction = np.cos(2*np.pi*t) >= 0
        early, late = d < 58474, d >= 58494
        for variant, u, v in [("standard", x, y), alternate(name, d), ("detrend", x, y)]:
            def half(mask):
                h = Series(t[mask], direction[mask], u[mask], v[mask])
                if variant == "detrend":
                    for z in (h.x, h.y):
                        z -= h.t * (h.t @ z / (h.t @ h.t))
                return h

            a, b = half(early), half(late)
            params, _ = a.fit(test)
            observed = float(b.evaluate(test, params))
            leave_out = [float(half(late & (d != time)).evaluate(test, params))
                         for time in d[late]]
            row = dict(name=name, variant=variant, slope=params[0],
                       early=float(a.evaluate(test, params)), late=observed,
                       late_corr=np.corrcoef(b.x, b.y)[0, 1],
                       late_slope=b.x @ b.y / (b.x @ b.x),
                       late_rms_x=rms(b.x), late_rms_y=rms(b.y),
                       omit_min=min(leave_out), omit_max=max(leave_out),
                       omit_above_half=sum(s >= .5 for s in leave_out))
            if variant == "standard":
                row["as_high"], row["total"] = exact_rank(b, test, params, observed)
            rows.append(row)
    result = pd.DataFrame(rows)
    print(result.to_string(index=False))
    result.to_csv(HERE / "diagnostics.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    run()
