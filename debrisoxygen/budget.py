"""Budget ratios are capacities divided by observed oxygen in atom counts."""
import csv

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from retrieve import CACHE, retrieve


IDS = [202, 204, 224, 225, 226, 228, 230, 233, 234, 235, 237,
       242, 243, 244, 247, 253, 347]
BASIC = ["O", "Mg", "Si", "Fe", "Ca"]
N = 65536
WEIGHTS = np.array([1., 2., 1.5, 1.])
HORIZONS = [0., 0.25, 1., 3.]


def catalog():
    rows = list(csv.reader(open(CACHE / "WDInputData.csv")))
    table = pd.DataFrame([r for r in rows[1:] if len(r) == len(rows[0])],
                         columns=rows[0])
    table["ID"] = table.ID.astype(int)
    assert table.ID.is_unique
    table = table.set_index("ID").loc[IDS]
    assert set(table.atmosphere) == {"He"}
    assert table.Star.is_unique
    return table


def read_vector(row, elements, fmt):
    return np.array([float(row[fmt.format(e)]) for e in elements])


def draw(i, row, elements):
    y = read_vector(row, elements, "log({}/H(e))")
    err = read_vector(row, elements, "log({}/H(e))e")
    assert np.all(err > 0) and np.isfinite(y).all()
    # Independent stream per element. The first five do not change when adding C.
    z = np.stack([np.random.default_rng([28041, i, j]).standard_normal(N)
                  for j in range(len(y))], axis=1)
    worst = y + 2 * err * np.array([-1] + [1]*(len(y)-1))
    logs = np.vstack([y, worst, y + z*err])
    return 10**(logs[:, 1:] - logs[:, :1])


def exponent(times):
    assert np.all(times > 0)
    return times[1] * (1/times[1:] - 1/times[0])


def capacity(terms, coef, time=1., separate=False):
    a = terms.sum(axis=-1)
    factors = np.exp(coef * time)
    if separate:
        return (terms * np.maximum(1., factors)).sum(axis=-1)
    return np.maximum(a, (terms*factors).sum(axis=-1))


def first_possible(terms, coef):
    if terms.sum() >= 1:
        return 0.
    if capacity(terms, coef, 10) < 1:
        return np.nan
    return brentq(lambda t: capacity(terms, coef, t) - 1, 0., 10.)


def measure(i, row, times, carbon=False):
    ratios = draw(i, row, BASIC + ["C"]*carbon)
    weights = np.r_[WEIGHTS * 1.25, [2.]*carbon]
    terms = weights * ratios
    coef = exponent(times)
    bound = capacity(terms, coef)
    minimum = first_possible(terms[0], coef)
    result = dict(id=i, star=row.Star, mg_years=times[1], min_mg=minimum,
                  min_years=minimum*times[1], worst2=bound[1])
    for u, suffix in zip(HORIZONS, ["0", "025", "1", "3"]):
        a = capacity(terms, coef, u)
        result["budget"+suffix] = a[0]
        result["excess"+suffix] = np.mean(a[2:] < 1)
    # Keep the lookback fixed at one *nominal* Mg time while varying settling.
    adverse = times * .8
    adverse[0] = times[0] * 1.2
    stress = exponent(adverse) * times[1] / adverse[1]
    result.update(shared_low=np.quantile(bound[2:], .05),
                  shared_high=np.quantile(bound[2:], .95),
                  robust=np.mean(bound[2:] < 1) >= .95,
                  strict=np.mean(bound[2:] < 1) > 1-.05/len(IDS))
    for name in ("separate", "stress", "bare", "extra", "metal"):
        factors = weights.copy()
        if name in ("bare", "extra"):
            factors[:4] = WEIGHTS * (1 if name == "bare" else 1.5)
        if name == "metal":
            factors[2] = 0.
        b = capacity(ratios*factors, stress if name == "stress" else coef,
                     separate=(name == "separate"))
        result[name] = b[0]
        result[name+"_fraction"] = np.mean(b[2:] < 1)
    return result


def primary():
    out = []
    for i, row in catalog().iterrows():
        a = measure(i, row, read_vector(row, BASIC, "t_{}"))
        a.update(reference=row.Source, notes=row.Notes)
        out.append(a)
    results = pd.DataFrame(out).sort_values(["budget1", "id"])
    results.insert(0, "rank", range(1, len(results)+1))
    results.to_csv("primary.csv", index=False, float_format="%.12g")
    keep = results[results.robust | (results["rank"] == 1)]
    keep[["id", "star", "rank", "robust"]].to_csv("forecast.csv", index=False)
    print(results[["id", "star", "budget0", "budget1", "min_mg", "excess1",
                   "worst2", "stress", "robust"]].to_string(index=False))


if __name__ == "__main__":
    retrieve()
    primary()
