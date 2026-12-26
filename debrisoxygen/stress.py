"""Sensitivity of the PG 1225−079 contrast to error assignments and sinking."""
import csv

import numpy as np
import pandas as pd

from budget import CACHE, read_vector
from checks import grid
from contrast import CUT, extreme, new_stars
from minerals import PLANES, polygons, references


def diagnostic(refs, plane, row, times, name, t, variant):
    outer, _ = polygons(refs, times, plane, t, 64)
    lo, hi = extreme(outer)
    contrast = np.array([-.5, 1., -.5])
    z = read_vector(row, plane, "log({}/H(e))")@contrast
    error = read_vector(row, plane, "log({}/H(e))e")
    wider = read_vector(variant, plane, "log({}/H(e))e")
    def sigma(err):
        return np.linalg.norm(err*contrast)
    extra = np.sqrt(max(((z-hi)/CUT)**2-sigma(error)**2, 0)/1.5) if z > hi else 0.
    return dict(model=name, horizon=t, element=plane[1], mg_years=float(times.t_Mg),
                contrast=z, low=lo, high=hi, margin=(z-hi)/sigma(error),
                synthetic=(z-hi)/sigma(wider), floor=(z-hi)/sigma(np.maximum(error, .1)),
                extra_dex=extra)


def main():
    row = new_stars().loc[229]
    data = list(csv.reader(open(CACHE/"WDInputData.csv")))
    alt = pd.Series(dict(zip(data[0], next(a for a in data if a[0] == "380"))))
    assert alt.Star == row.Star and alt.Source == "Synthetic"
    for plane in PLANES:
        np.testing.assert_equal(read_vector(row, plane, "log({}/H(e))"),
                                read_vector(alt, plane, "log({}/H(e))"))
    refs = references()
    scenarios = {"legacy": row}
    for model in (0, 1):
        times = row.copy()
        ids = {"Mg": 12, "Si": 14, "Ca": 20, "Ti": 22, "Cr": 24, "Fe": 26}
        interp = grid(model, list(ids.values()))
        tau = 10.**interp([float(row.logg), float(row.T_eff), float(row["log(Ca/H(e))"])])[0]
        for el, val in zip(ids, tau):
            times["t_"+el] = str(val)
        scenarios["ov"+str(model)] = times
    # Post-audit sensitivity. Xu et al. (2013) Table 5 has an older set of
    # timescales and includes two new ultraviolet abundance measurements.
    table = row.copy()
    for element, time, abundance, error in [
            ("Mg", 4.8, -7.50, .20), ("Si", 3.0, -7.45, .10), ("Ca", 1.9, -8.06, .03),
            ("Ti", 1.8, -9.45, .02), ("Cr", 1.9, -9.27, .06), ("Fe", 2.1, -7.42, .07)]:
        assert float(row[f"log({element}/H(e))"]) == abundance
        assert float(row[f"log({element}/H(e))e"]) == error
        table[f"t_{element}"] = str(time*1e6)
    scenarios["xu2013"] = table
    result = pd.DataFrame([diagnostic(refs, plane, row, times, name, step/20, alt)
                           for name, times in scenarios.items() for plane in PLANES
                           for step in range(201)])
    for key, frame in result.groupby(["model", "element"]):
        print(key, "first failure", frame.loc[frame.margin < CUT, "horizon"].min())
    print(result.loc[result.horizon == 1].to_string(index=False))
    result.to_csv("stress.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    main()
