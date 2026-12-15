"""Continuous temperature certificates for the finite tabulated passbands.

At z=x_min/T multiply every Planck channel by exp(z)-1. Every summand is
then a nonnegative multiple of (exp(z)-1)/(exp(r*z)-1), r>=1. These factors
are nonincreasing from 1/r to 0 (or 1 for r=1). This supplies enclosures
on entire intervals, including both tails, using two endpoint evaluations.
"""

import numpy as np
import pandas as pd
from scipy.optimize import brentq, linprog

from mixtures import data, grid, optimize
from sources import geometric, hot_distance, hottest, save
from thermal import AREF, PREF, mean_power, model

MIN_X4 = brentq(lambda z: 4 * (-np.expm1(-z)) - z, 3.0, 5.0)


class Checker:
    def __init__(self):
        self.bb = model()
        self.nodes = {}
        self.records = []

    def endpoint(self, z):
        missing = np.unique([x for x in z if x not in self.nodes])
        if len(missing):
            value = self.bb.at(missing)
            self.nodes.update(zip(missing, value, strict=True))
        return np.array([self.nodes[x] for x in z])

    def right(self, lo, hi, kind):
        if kind == "zero":
            return np.zeros_like(lo)
        if kind == "area":
            return np.expm1(np.minimum(lo, 700.0))
        if kind == "power":
            # The transformed bolometric cost has a single minimum at
            # 4*(1-exp(-z))=z. Clipping beyond 700 gives a lower bound.
            v = np.minimum(np.clip(MIN_X4, lo, hi), 700.0)
            return mean_power(self.bb.xmin / v) * np.expm1(v)
        raise ValueError(kind)

    def verify(self, case, weight, kind="zero", tmin=0.0, tmax=np.inf):
        # Prove weight @ S(T) <= RHS(T) across the indicated interval,
        # to floating-point accuracy. Report the worst scaled slack.
        w = np.asarray(weight)
        z0 = 0.0 if np.isinf(tmax) else self.bb.xmin / tmax
        z1 = np.inf if tmin == 0 else self.bb.xmin / tmin
        z = np.geomspace(1.0e-5, 1.0e5, 321)
        z = np.r_[z0, z[(z > z0) & (z < z1)], z1]
        a, b = z[:-1], z[1:]
        n = 0
        margin = np.inf
        for depth in range(50):
            left = self.endpoint(a)
            right = self.endpoint(b)
            cap = self.right(a, b, kind)
            upper = left @ np.maximum(w, 0.0) + right @ np.minimum(w, 0.0)
            scale = left @ abs(w) + cap + 1.0e-300
            slack = (cap - upper) / scale
            success = slack > 1.0e-12
            if success.any():
                margin = min(margin, slack[success].min())
            n += int(success.sum())
            if success.all():
                self.records.append(
                    dict(
                        case=case,
                        kind=kind,
                        t_min=tmin,
                        t_max=tmax,
                        intervals=n,
                        depth=depth,
                        relative_margin=margin,
                        **{f"w{j}": v for j, v in enumerate(w)},
                    )
                )
                return
            a, b = a[~success], b[~success]
            v = np.where(np.isinf(b), 2 * a, (a + b) * 0.5)
            if np.any(v <= a) or np.any(v >= b) or len(a) > 40000:
                break
            a, b = np.r_[a, v], np.r_[v, b]
        raise ArithmeticError(
            f"Unverified {case} z={a[:4]} .. {b[:4]}, {len(a)} intervals"
        )


def ratio_bounds(chk):
    bb = chk.bb
    c2, c3, c4 = data().y[-3:]
    x, y = c2 / c3, c4 / c3
    hot = bb.temp(x)
    weight = np.array([0.0, 0.0, 1.0, -x, 0.0])
    chk.verify("required_hot", weight, tmax=hot - 0.01)
    ray = bb.rayleigh
    rmax = ray[2] / ray[3] + 1.0e-5
    chk.verify("RJ_ratio", [0, 0, 1, -rmax, 0])
    rows = []
    for f in [4, 2, 1]:
        geo = geometric()
        t = hottest(geo["edge_au"], f)
        ratio = bb.colour(t) + 1.0e-5
        chk.verify(f"edge_{f}", [0, 0, 1, -ratio, 0], tmax=t)
        rows.append(
            {
                "faces": f,
                "edge_au": geo["edge_au"],
                "T_max": t,
                "max_W2_W3": ratio,
                "hot_required": hot,
                "max_hot_distance_au": hot_distance(hot, f),
                "min_hot_W2": (1 - ratio / x) / (1 - ratio / rmax),
                "C2_missing_mJy": c2 - ratio * c3,
            }
        )
    save(pd.DataFrame(rows), "hot.csv")
    print(pd.DataFrame(rows).round(6).to_string(index=False))
    rows = []
    for Tmax in [np.inf, 1800.0, 1500.0]:
        high = ray if np.isinf(Tmax) else bb.spectrum(Tmax)
        hx, hy = high[[2, 4]] / high[3]

        def line(t, high_x=hx, high_y=hy):
            low = bb.spectrum(t)
            lx, ly = low[[2, 4]] / low[3]
            m = (high_y - ly) / (high_x - lx)
            return m, high_y - m * high_x

        def residual(t, through=line):
            m, k = through(t)
            return m * x + k - y

        cut = brentq(residual, 70.0, 400.0)
        m, k = line(cut + 0.01)
        k += -residual(cut + 0.01) / 2.0
        assert y > m * x + k
        chk.verify("cold_" + str(Tmax), [0, 0, -m, -k, 1.0], tmin=cut + 0.01, tmax=Tmax)
        rows.append(
            {
                "Tmax": Tmax,
                "cold_required": cut,
                "upper_T": cut + 0.01,
                "slope": m,
                "intercept": k,
                "positive_excess_mJy": c4 - m * c2 - k * c3,
            }
        )
    save(pd.DataFrame(rows), "cold.csv")
    print(pd.DataFrame(rows).round(8).to_string(index=False))


def minimum(chk, bands, objective):
    obs = data(bands)
    a = obs.y[-len(bands) :]
    # Rescale variables to keep the Planck columns comparable. A constructive
    # finite grid solution is paired with an independently checked lower bound.
    T, f = grid(low=15.0, high=1.0e7, count=4201)
    F = f[:, obs.bands]
    if objective == "power":
        cost = mean_power(T)
        scale = cost
    elif objective == "W1":
        cost = f[:, 1]
        scale = F.max(axis=1)
    elif objective == "area":
        cost = np.ones(len(T))
        scale = F.max(axis=1)
        # Discard only extremely cold, prohibitively inefficient points from
        # the constructive solve. The bound below still covers all T>0.
        mask = scale > 1.0e-9
        T, f, F, scale, cost = [v[mask] for v in [T, f, F, scale, cost]]
    else:
        raise ValueError(objective)
    lp = linprog(
        cost / scale,
        A_eq=(F / scale[:, None]).T,
        b_eq=a,
        method="highs",
        options={
            "dual_feasibility_tolerance": 1.0e-9,
            "primal_feasibility_tolerance": 1.0e-9,
        },
    )
    assert lp.success, lp.message
    place = np.flatnonzero(lp.x > 0)
    coeff = lp.x / scale
    np.testing.assert_allclose(coeff @ F, a, atol=1.0e-6)
    key = "".join(map(str, bands))
    label = objective + "_" + key
    w = np.zeros(5)
    w[obs.bands] = lp.eqlin.marginals
    w[obs.bands] -= 2.0e-5 * np.max(abs(w))
    lower = w[obs.bands] @ a
    if objective == "W1":
        w[1] = -1.0
    chk.verify(label, w, "zero" if objective == "W1" else objective)
    rows = [
        dict(
            case=label,
            temp=T[j],
            area_m2=AREF * coeff[j],
            power_W=PREF * mean_power(T[j]) * coeff[j],
            **{f"W{b}": f[j, b] * coeff[j] for b in range(1, 5)},
        )
        for j in place
    ]
    val = {
        "case": label,
        "lower": lower,
        "constructive": lp.fun,
        "unit": {"power": "1e22 W", "W1": "mJy", "area": "1e17 m^2"}[objective],
        "relative_gap": 1.0 - lower / lp.fun,
    }
    return val, rows


def distances(chk):
    rows = []
    for bands in [(2, 3), (2, 3, 4)]:
        obs = data(bands)
        edge = geometric()["edge_au"]
        for name, lo, hi in [
            ("grey_grain", 0.0, hottest(edge, 4)),
            ("two_faces", 0.0, hottest(edge, 2)),
            ("one_face", 0.0, hottest(edge, 1)),
            ("nominal", 0.0, np.inf),
            ("dust", 100.0, 1800.0),
        ]:
            T, F = grid(low=max(lo, 10.0), high=min(hi, 1.0e7), count=3201)
            best, _, w = optimize(obs, T, F)
            if best["distance"] < 1.0e-6:
                continue
            # Tiny inward shift gives strictly feasible continuous dual weights.
            w -= 1.0e-6
            w /= max(1.0, np.sum(abs(w) * obs.sig))
            assert w @ obs.m <= 0.0 and abs(w) @ obs.sig <= 1.0000001
            case = name + "_" + "".join(map(str, bands))
            v, z = obs.fold(w)
            chk.verify(case + "_variable", v, tmin=lo, tmax=hi)
            chk.verify(case + "_stationary", z, tmin=lo, tmax=hi)
            row = {
                "case": case,
                "lower": w @ obs.y,
                "constructive": best["distance"],
                "star": w @ obs.m,
                "dual_norm": abs(w) @ obs.sig,
            }
            row.update(dict(zip(obs.labels, w, strict=True)))
            rows.append(row)
    result = pd.DataFrame(rows)
    print(result[["case", "lower", "constructive"]].round(6).to_string(index=False))
    save(result, "distances.csv")


def main():
    chk = Checker()
    ratio_bounds(chk)
    out = []
    supp = []
    for group in [(2, 3), (2, 3, 4)]:
        for goal in ["power", "area", "W1"]:
            item, components = minimum(chk, group, goal)
            out.append(item)
            supp += components
            print(item, flush=True)
    save(pd.DataFrame(out), "minima.csv")
    save(pd.DataFrame(supp), "minimizers.csv")
    distances(chk)
    save(pd.DataFrame(chk.records), "bounds.csv", "%.17g")


if __name__ == "__main__":
    main()
