"""Frozen diagnostics, with carbon and independently interpolated grids."""
import csv

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

from budget import BASIC, catalog, measure, read_vector
from retrieve import CACHE, retrieve


GRAVITIES = [750, 775, 800, 825, 850]
NUMBERS = [8, 12, 14, 26, 20, 6]  # O, Mg, Si, Fe, Ca, C


def grid(overshoot, numbers=NUMBERS):
    blocks = []
    for g in GRAVITIES:
        fname = CACHE / f"timescales_He_g{g}_ov{overshoot}.csv"
        tables = {}
        with open(fname) as f:
            rows = csv.reader(f)
            header = next(rows)
            assert float(header[1]) == g/100 and float(header[3]) == overshoot
            for key, *vals in rows:
                if key == "Teff":
                    temperature = float(vals[0])
                    tables[temperature] = {}
                elif key == "CaHe":
                    axis = np.array(vals, float)
                    if tables[temperature] or len(tables) > 1 or blocks:
                        np.testing.assert_array_equal(axis, calcium)
                    calcium = axis
                elif key.isdigit() and int(key) in numbers:
                    tables[temperature][int(key)] = np.array(vals, float)
        if blocks:
            assert list(tables) == temperatures
        temperatures = list(tables)
        blocks.append(np.stack([np.column_stack([tables[t][z] for z in numbers])
                                for t in temperatures]))
    data = np.stack(blocks)
    assert np.isfinite(data).all()
    return RegularGridInterpolator((np.array(GRAVITIES)/100, temperatures, calcium),
                                   data, bounds_error=False, fill_value=np.nan)


def measured(row):
    if not row["log(C/H(e))"]:
        return "missing"
    if row["log(C/H(e))"].startswith(("<", ">")):
        return "limit"
    e = float(row["log(C/H(e))e"] or "0")
    if e <= 0:
        return "limit" if e < 0 else "no_error"
    return "measured" if float(row.t_C or "0") > 0 else "no_time"


def checks():
    forecast = pd.read_csv("forecast.csv")
    fits = {f"ov{o}": grid(o) for o in [0, 1]}
    results, coverage = [], []
    for i, row in catalog().iterrows():
        kind = measured(row)
        included = kind == "measured"
        elements = BASIC + ["C"]*included
        params = read_vector(row, ["logg", "T_eff", "log(Ca/H(e))"], "{}")
        models = {"legacy": read_vector(row, elements, "t_{}")}
        for label, func in fits.items():
            tau = 10.**func(params)[0, :len(elements)]
            if np.isfinite(tau).all():
                models[label] = tau
        coverage.append(dict(id=i, star=row.Star, diagnostic=i in set(forecast.id),
                             carbon=kind, logg=params[0], teff=params[1], ca=params[2],
                             grids=len(models)-1))
        for label, times in models.items():
            for carbon in range(1+int(included)):
                t = times[:5+carbon]
                data = measure(i, row, t, bool(carbon))
                data.update(model=label, with_C=bool(carbon))
                data.update({f"years_{el}": a for el, a in zip(elements, t)})
                results.append(data)
    df = pd.DataFrame(results)
    df.to_csv("comparisons.csv", index=False, float_format="%.12g")
    sample = pd.DataFrame(coverage)
    sample.to_csv("coverage.csv", index=False)
    print(sample.to_string(index=False))
    print(df[df.id.isin(forecast.id) | df.robust][[
        "id", "star", "model", "with_C", "mg_years", "min_mg", "budget0",
        "budget1", "excess1", "stress_fraction", "robust"]].to_string(index=False))


if __name__ == "__main__":
    retrieve()
    checks()
