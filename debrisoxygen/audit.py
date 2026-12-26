"""Exact bounds for both contrasts and independent published-input checks."""
import csv

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.spatial import ConvexHull
from scipy.special import ndtr, ndtri
from scipy.stats import qmc

from minerals import references
from retrieve import CACHE, retrieve

CUT = 1.644854
PLANES = {"Ca": ("Ca", "Si", "Mg"), "Ti": ("Ti", "Cr", "Fe")}
CONTRAST = np.array([1., -.5, -.5])
NUMBER = dict(O=8, Mg=12, Si=14, Ca=20, Ti=22, Cr=24, Fe=26, C=6)


def vector(row, elements, field):
    return np.array([float(row[field.format(el)]) for el in elements])


def interpolate(overshoot, g, temp, ca):
    # Independent interpolation in the three coordinates, in log years.
    gravities = np.arange(750, 851, 25)
    by_gravity = []
    assert gravities[0] <= 100*g <= gravities[-1]
    for gravity in gravities:
        sections = {}
        with open(CACHE/f"timescales_He_g{gravity}_ov{overshoot}.csv") as f:
            for tag, *cells in csv.reader(f):
                if tag == "Teff":
                    key = float(cells[0])
                    sections[key] = {}
                elif tag == "CaHe":
                    axis = np.array(cells, float)[::-1]
                    assert axis[0] <= ca <= axis[-1] and np.all(np.diff(axis) > 0)
                elif tag.isdigit():
                    sections[key][int(tag)] = np.interp(ca, axis, np.array(cells, float)[::-1])
        assert min(sections) <= temp <= max(sections) and np.all(np.diff(list(sections)) > 0)
        by_gravity.append([np.interp(temp, list(sections), [block[z] for block in sections.values()])
                           for z in NUMBER.values()])
    return {el: 10**np.interp(g*100, gravities, values)
            for el, values in zip(NUMBER, np.array(by_gravity).T)}


def upper_line(abundance, times):
    initial = (np.log10(abundance) @ CONTRAST).max()
    # Coefficient in dex per magnesium time, before maximizing over age.
    slope = -times["Mg"] * (CONTRAST @ (1 / times["plane"])) / np.log(10.)
    return initial, slope


def exact(abundance, times, horizon):
    initial, slope = upper_line(abundance, times)
    upper = initial + horizon*max(0., slope)
    # x = first comparison / denominator, y = numerator / denominator.
    fresh = abundance[:, [1, 0]] / abundance[:, [2]]
    tau = times["plane"]
    change = np.exp(horizon*times["Mg"]*(1/tau[2] - 1/tau[[1, 0]]))
    points = np.vstack([fresh, fresh*change])
    vertices = points[ConvexHull(points).vertices]
    step = np.roll(vertices, -1, axis=0) - vertices
    x, y = vertices.T
    dx, dy = step.T
    # Stationary fraction along each edge of the endpoint hull.
    u = np.divide(y*dx - 2*x*dy, dx*dy, out=np.zeros_like(x), where=dx*dy != 0)
    use = (u > 0) & (u < 1)
    candidates = np.vstack([vertices, vertices[use] + u[use, None]*step[use]])
    ratio = candidates[:, 1] / np.sqrt(candidates[:, 0])
    x0, y0 = candidates[ratio.argmin()]
    # Tangent certificate applies to every raw row at both endpoints.
    assert np.min((2*x0*points[:, 1]) / (y0*(points[:, 0]+x0))) >= 1 - 1e-10
    direct = np.log10(points[:, 1] / np.sqrt(points[:, 0]))
    assert abs(direct.max() - upper) < 1e-10
    return np.log10(ratio.min()), upper


def contrast_audit(stars, refs):
    results = []
    for sample in ("original", "transfer"):
        for r in pd.read_csv(sample+"_contrast.csv").itertuples():
            row, elements = stars[r.id], PLANES[r.element]
            times = dict(Mg=float(row["t_Mg"]), plane=vector(row, elements, "t_{}"))
            lo, hi = exact(refs[list(elements)].values, times, r.horizon)
            z = vector(row, elements, "log({}/H(e))") @ CONTRAST
            err = np.linalg.norm(vector(row, elements, "log({}/H(e))e") * CONTRAST)
            np.testing.assert_allclose([r.contrast, r.sigma], [z, err], atol=1e-10)
            assert lo >= r.low - 1e-10 and hi <= r.high + 1e-10
            side = int(z >= hi+CUT*err)-int(z <= lo-CUT*err)
            results.append(dict(id=r.id, star=r.star, element=r.element, horizon=r.horizon,
                                low=lo, high=hi, lower_slack=max(0., lo-r.low),
                                upper_slack=max(0., r.high-hi), planned=r.side, exact=side))
    return pd.DataFrame(results)


def pg(row, refs):
    # Xu et al. (2013), Table 5. Units for t are Myr.
    times = dict(Mg=4.8, Si=3.0, Fe=2.1, Ca=1.9, Cr=1.9, Ti=1.8)
    np.testing.assert_array_equal(vector(row, times, "log({}/H(e))"),
                                  [-7.50, -7.45, -7.42, -8.06, -9.27, -9.45])
    np.testing.assert_array_equal(vector(row, times, "log({}/H(e))e"),
                                  [.20, .10, .07, .03, .06, .02])
    models = {"legacy": {e: float(row["t_"+e]) for e in times},
              "ov0": interpolate(0, 8., 10800., -8.06),
              "ov1": interpolate(1, 8., 10800., -8.06),
              "xu2013": {e: t*1e6 for e, t in times.items()}}
    check = pd.read_csv("stress.csv")
    out = []
    for model, tau in models.items():
        for element, cols in PLANES.items():
            raw = refs[list(cols)].values
            t = dict(Mg=tau["Mg"], plane=np.array([tau[el] for el in cols]))
            hi, slope = upper_line(raw, t)
            bound = hi + max(0., slope)
            old = check[(check.model == model) & (check.element == element)]
            assert len(old) == 201
            assert np.all(old.high + 1e-9 >= hi + old.horizon*max(0., slope))
            for variant in (["adopted", "UV"] if element == "Ti" else ["unused"]):
                y = vector(row, cols, "log({}/H(e))")
                sigma = vector(row, cols, "log({}/H(e))e")
                if variant == "UV":
                    assert cols[2] == "Fe" and y[2] == -7.42 and sigma[2] == .07
                    y[2], sigma[2] = -7.45, .23  # Xu et al. (2013), Table 2
                z, e = y @ CONTRAST, np.linalg.norm(sigma * CONTRAST)
                distance = z - CUT*e - hi
                crossing = 0. if distance < 0 else (distance/slope if slope > 0 else np.inf)
                out.append(dict(model=model, element=element, iron=variant, mg_years=tau["Mg"],
                                contrast=z, sigma=e, upper0=hi, slope=slope, upper1=bound,
                                margin=(z-bound)/e, critical_Mg=crossing))
    return pd.DataFrame(out)


def oxygen(row):
    # Xu et al. (2017), Table 1. Abundances and times are base-10 logs.
    cols = ("O", "Mg", "Si", "Fe", "Ca", "C")
    fit = {"I": ([-6.62, -8.16, -8.03, -8.15, -9.26, -7.29], [.23, .20, .31, .14, .10, .17]),
           "II": ([-6.51, -8.11, -7.87, -7.99, -9.31, -7.28], [.22, .20, .26, .10, .10, .31])}
    np.testing.assert_array_equal(vector(row, cols, "log({}/H(e))"), fit["I"][0])
    np.testing.assert_array_equal(vector(row, cols, "log({}/H(e))e"), fit["I"][1])
    models = {"legacy": vector(row, cols, "t_{}"),
              "xu2017": 10.**np.array([6.113, 6.115, 6.106, 5.925, 5.935, 6.164])}
    # Original streams for comparability, independent Sobol check on the five loads.
    noise = np.stack([np.random.default_rng([28041, 237, j]).normal(size=65536)
                      for j in range(len(cols))], axis=1)
    nodes = np.stack([ndtri(qmc.Sobol(5, scramble=True, seed=6700+j).random_base2(15))
                      for j in range(8)])
    out = []
    for version, (y, e) in fit.items():
        # Interpolate at the calcium abundance of each fit. Keep the two
        # published sets of times fixed when substituting new abundances.
        for gravity in (8.04, 7.95):
            for ov in (0, 1):
                values = interpolate(ov, gravity, 14490., y[cols.index("Ca")])
                models[f"g{gravity:.2f}_ov{ov}"] = np.array([values[k] for k in cols])
        if version == "I":
            np.testing.assert_allclose(models["legacy"], models["g8.04_ov1"], rtol=2e-6)
        atoms = 10.**(noise*e + y)
        loads = 10.**(nodes*e[1:] + y[1:])
        for label, tau in models.items():
            for carbon in (False, True):
                fresh = np.array([1.25, 2.5, 1.875, 1.25, 2.*carbon])
                rate = tau[1]*(1/tau[1:] - 1/tau[0])
                aged = fresh*np.exp(rate)
                measured = 10.**np.array(y[1:])

                def nominal(age):
                    return max(measured @ fresh, measured @ (fresh*np.exp(rate*age))) / 10**y[0]

                age = brentq(lambda age: nominal(age)-1, 0., 10.)
                capacity = np.maximum(atoms[:, 1:] @ fresh, atoms[:, 1:] @ aged)
                prob = np.mean(capacity < atoms[:, 0])
                bound = np.maximum(loads @ fresh, loads @ aged)
                direct = ndtr((y[0]-np.log10(bound))/e[0]).mean(axis=1)
                assert abs(prob - direct.mean()) < .006
                out.append(dict(atmosphere=version, settling=label, with_C=carbon, mg_years=tau[1],
                                capacity=nominal(1.), min_Mg=age, min_years=age*tau[1],
                                fraction=prob, integral=direct.mean(), spread=direct.std(ddof=1)))
    results = pd.DataFrame(out)
    earlier = pd.read_csv("comparisons.csv").query("id==237 and model=='legacy'").sort_values("with_C")
    here = results.query("atmosphere=='I' and settling=='legacy'")
    np.testing.assert_allclose(here[["capacity", "min_Mg", "fraction"]].values,
                               earlier[["budget1", "min_mg", "excess1"]].values, atol=1e-9)
    return results


def main():
    retrieve()
    refs = references()
    with open(CACHE/"WDInputData.csv") as f:
        stars = {int(r["ID"]): r for r in csv.DictReader(f)}
    both = contrast_audit(stars, refs)
    tested = pg(stars[229], refs)
    budgets = oxygen(stars[237])
    assert len(both) == 90 and len(tested) == 12 and len(budgets) == 24
    np.testing.assert_array_equal(both.exact, both.planned)
    print("Maximum excess widths", both[["lower_slack", "upper_slack"]].max())
    print("Changed decisions", (both.exact != both.planned).sum())
    print(tested.to_string(index=False))
    print(budgets.to_string(index=False))
    for name, table in [("audit", both), ("audit_pg", tested), ("audit_oxygen", budgets)]:
        table.to_csv(name+".csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    main()
