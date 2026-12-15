"""Positive mixtures of fixed spectra, with a Ks-anchored stellar component."""

from dataclasses import dataclass
from functools import cache

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from sources import DMAG, F0, ROOT, geometric, hottest, ratios, save, secondary, stars
from thermal import AREF, PREF, mean_power, model


@dataclass
class Dataset:
    labels: list
    bands: np.ndarray
    expected: np.ndarray
    sig: np.ndarray
    wd: np.ndarray
    m: np.ndarray

    @property
    def y(self):
        return self.expected - self.wd

    def fold(self, w, kappa=1.0, ks="mean"):
        n = len(self.bands)
        v = np.zeros(5)
        z = np.zeros(5)
        z[0] = w[0] if ks != "absent" else 0.0
        v[0] = (
            kappa
            * z[0]
            * {"mean": 1.0, "absent": 0.0, "minimum": 0.0, "maximum": 2.0}[ks]
        )
        z[self.bands] = w[1 : n + 1]
        v[self.bands] = kappa * w[1 : n + 1] + w[n + 1 :]
        return v, z


@cache
def photometry():
    return pd.read_csv(ROOT / "fits.csv")


@cache
def refs():
    return pd.read_csv(ROOT / "templates.csv").set_index("template")


def data(
    bands=(2, 3, 4),
    ref="median_bp_rp",
    subset="common",
    method="primary",
    catalog=False,
    extra_mag=0.0,
    draw=None,
):
    f = photometry()
    g = f[(f.run == "four") & (f.subset == subset) & (f.method == method)].set_index(
        "band"
    )
    bands = np.asarray(bands)
    labels = ["Ks"] + [f"M{i}" for i in bands] + [f"C{i}" for i in bands]
    star, _ = stars()
    k = F0[0] * np.exp(-DMAG * star.Ksmag)
    mean = g.intercept.loc[bands].to_numpy()
    se = g.se_M.loc[bands].to_numpy()
    c = g.cosine.loc[bands].to_numpy()
    if draw is not None:
        mean = np.array([draw[f"M{i}"] for i in bands])
        c = np.array([draw[f"C{i}"] for i in bands])
    if catalog:
        mean = F0[bands] * np.exp(-DMAG * np.array([star[f"w{j}mpro"] for j in bands]))
        se = mean * DMAG * np.array([star[f"w{j}sigmpro"] for j in bands])
    y = np.r_[k, mean, c]
    se = np.hypot(se, DMAG * extra_mag * mean)
    err = np.r_[k * DMAG * star.e_Ksmag, se, g.se_C.loc[bands].to_numpy()]
    i = np.r_[0, bands]
    wd = np.r_[secondary()[-1][i], np.zeros(len(bands))]
    colours = ratios(refs().loc[ref])
    m = np.r_[colours[i], np.zeros(len(bands))]
    return Dataset(labels, bands, y, err, wd, m)


@cache
def grid(low=10.0, high=1.0e6, count=801, stretch=1.0, beta=0.0, knee=10.0):
    T = np.geomspace(low, high, count)
    return T, model(stretch, beta, knee).evaluate(T)


def columns(obs, basis, kappa=1.0, ks="mean", free=False):
    G = basis[:, obs.bands].T
    V = np.vstack(
        [
            kappa
            * {"mean": 1.0, "minimum": 0.0, "maximum": 2.0, "absent": 0.0}[ks]
            * basis[:, 0],
            kappa * G,
            G,
        ]
    )
    Z = np.vstack([basis[:, 0] * (ks != "absent"), G, np.zeros_like(G)])
    if free:
        Z = np.eye(len(obs.y))[:, : len(obs.bands) + 1]
    return np.column_stack([obs.m, V, Z])


def optimize(obs, T, f, kappa=1.0, ks="mean", free=False, box=None, max_Ks=None):
    A = columns(obs, f, kappa, ks, free)
    if max_Ks is not None:
        assert box is None
    # Normalize each column. For the energy problem use units of 10^22 W
    # to avoid large costs at very hot or very cold temperatures.
    if box is None:
        scale = A.max(axis=0)
        assert np.all(scale > 0.0)
        H = np.vstack([A, -A]) / scale
        constraints = np.column_stack([H, -np.tile(obs.sig, 2)])
        rhs = np.r_[obs.y, -obs.y]
        if max_Ks is not None:
            extra = A[0].copy()
            extra[0] = 0.0
            constraints = np.vstack([constraints, np.r_[extra / scale, 0.0]])
            rhs = np.r_[rhs, max_Ks * obs.expected[0]]
        sol = linprog(
            np.r_[np.zeros(len(scale)), 1.0],
            A_ub=constraints,
            b_ub=rhs,
            method="highs",
            options={
                "dual_feasibility_tolerance": 1.0e-9,
                "primal_feasibility_tolerance": 1.0e-9,
            },
        )
        assert sol.success, sol.message
        coeff = sol.x[:-1] / scale
        assert abs(sol.ineqlin.marginals @ rhs - sol.fun) < 1.0e-5
        assert np.max(sol.ineqlin.marginals @ constraints[:, :-1]) < 1.0e-6
        w = None
        if max_Ks is None:
            w = (
                sol.ineqlin.marginals[: len(obs.y)]
                - sol.ineqlin.marginals[len(obs.y) :]
            )
            assert abs(w @ obs.y - sol.fun) < 1.0e-5 and abs(w) @ obs.sig <= 1.00001
    else:
        assert not free
        scale = np.r_[1.0, mean_power(T) * kappa, mean_power(T)]
        H = np.vstack([A, -A]) / scale
        sol = linprog(
            np.r_[0.0, np.ones(len(scale) - 1)],
            A_ub=H,
            b_ub=np.r_[obs.y, -obs.y] + box * np.tile(obs.sig, 2),
            method="highs",
            options={
                "dual_feasibility_tolerance": 1.0e-9,
                "primal_feasibility_tolerance": 1.0e-9,
            },
        )
        if sol.status == 2:
            return None
        assert sol.success, sol.message
        coeff = sol.x / scale
        w = None
    fitted = A @ coeff + obs.wd
    errors = (fitted - obs.expected) / obs.sig
    worst = np.max(abs(errors))
    assert worst <= (sol.fun if box is None else box) + 1.0e-5
    support = []
    for j in np.flatnonzero(coeff > 0):
        if j == 0:
            row = {"component": "red", "Ks_mJy": coeff[j]}
        elif free and j > len(T):
            row = {"component": "free_" + obs.labels[j - len(T) - 1], "value": coeff[j]}
        else:
            k = (j - 1) % len(T)
            variable = j <= len(T)
            factor = kappa if variable else 1.0
            row = {
                "component": "variable" if variable else "stationary",
                "temp": T[k],
                "area_m2": AREF * coeff[j],
                "mean_power_W": mean_power(T[k]) * factor * coeff[j] * PREF,
            }
            for i, name in enumerate(["Ks", "W1", "W2", "W3", "W4"]):
                row[name + "_mJy"] = f[k, i] * coeff[j]
        support.append(row)
    summary = {
        "distance": worst,
        "red_Ks": coeff[0],
        "max_row": obs.labels[np.argmax(abs(errors))],
    }
    if box is not None:
        summary["power_pct"] = 100.0 * PREF * sol.fun / geometric()["lum"]
    for i, tag in enumerate(obs.labels):
        summary[tag] = fitted[i]
        summary["shift_" + tag] = errors[i]
        if w is not None:
            summary["dual_" + tag] = w[i]
    return summary, support, w


def main():
    variants = [
        ("nominal", {}, {}),
        ("half_mean", {}, {"kappa": 0.5}),
        ("half_amplitude", {}, {"kappa": 2.0}),
        ("free_residual", {}, {"free": True}),
        ("free_Ks3pct", {}, {"free": True, "max_Ks": 0.03}),
        ("Ks1pct", {}, {"max_Ks": 0.01}),
        ("Ks3pct", {}, {"max_Ks": 0.03}),
        ("Ks10pct", {}, {"max_Ks": 0.1}),
        ("no_Ks_excess", {}, {"ks": "absent"}),
        ("Ks_min", {}, {"ks": "minimum"}),
        ("Ks_max", {}, {"ks": "maximum"}),
        ("all_scans", {"subset": "all"}, {}),
        ("equal", {"method": "equal"}, {}),
        ("second", {"method": "second"}, {}),
        ("remove_stars", {"method": "subtract_star"}, {}),
        ("catalogue_means", {"catalog": True}, {}),
        ("matching_MG", {"ref": "median_MG"}, {}),
        ("matching_GK", {"ref": "median_GK"}, {}),
        ("extra_0.03mag", {"extra_mag": 0.03}, {}),
        ("W4_shift", {}, {}),
        ("grey_grain", {}, {}),
        ("one_face", {}, {}),
        ("two_faces", {}, {}),
        ("dust", {}, {}),
        ("dense", {}, {}),
        ("modified_10um", {}, {}),
        ("modified_2um", {}, {}),
        ("modified_2um_beta2", {}, {}),
    ]
    rows = []
    supports = []
    comp = []
    priors = []
    for bands in [(2, 3), (2, 3, 4)]:
        key = "".join(map(str, bands))
        nom = data(bands)
        for j, label in enumerate(nom.labels):
            priors.append(
                {
                    "bands": key,
                    "term": label,
                    "value": nom.expected[j],
                    "se": nom.sig[j],
                    "wd": nom.wd[j],
                    "stellar": nom.m[j] * (nom.y[0]) + nom.wd[j],
                    "excess": nom.y[j] - nom.m[j] * nom.y[0],
                }
            )
        for label, par, fitpar in variants:
            obs = data(bands, **par)
            args = {}
            if label == "W4_shift":
                args["stretch"] = 1.033
            if label in ["one_face", "two_faces", "grey_grain"]:
                args["high"] = float(
                    hottest(
                        geometric()["edge_au"],
                        {"one_face": 1, "two_faces": 2, "grey_grain": 4}[label],
                    )
                )
            if label == "dust":
                args.update(low=100.0, high=1800.0)
            if label == "dense":
                args["count"] = 3201
            if label.startswith("modified"):
                args.update(
                    beta=(2.0 if label.endswith("beta2") else 1.0),
                    knee=(2.0 if "2um" in label else 10.0),
                )
            T, f = grid(**args)
            answer, support, _ = optimize(obs, T, f, **fitpar)
            rows.append(dict(case=label, bands=key, **answer))
            if label.startswith("modified"):
                # Modified grains have a smaller bolometric emissivity.
                # Explicit Planck-mean estimates are in grains.py.
                for part in support:
                    part.pop("mean_power_W", None)
            supports.extend(dict(case=label, bands=key, **it) for it in support)
        for ref in list(refs().index)[:35]:
            case = data(bands, ref=ref)
            for kind, args in [
                ("unrestricted", {}),
                ("dust", {"low": 100.0, "high": 1800.0}),
            ]:
                ans, _, _ = optimize(case, *grid(**args))
                comp.append(dict(template=ref, bands=key, case=kind, **ans))
    df = pd.DataFrame(rows)
    save(df, "adjustments.csv")
    save(pd.DataFrame(supports), "components.csv")
    save(pd.DataFrame(priors), "budget.csv")
    save(pd.DataFrame(comp), "comparisons.csv")
    print(pd.DataFrame(priors).round(5).to_string(index=False))
    print(
        df.pivot(index="case", columns="bands", values="distance").round(5).to_string()
    )
    print(df.query("case=='nominal'").round(5).to_string(index=False))
    print(
        pd.DataFrame(supports).query("case=='nominal'").round(5).to_string(index=False)
    )
    print(pd.DataFrame(comp).groupby(["bands", "case"]).distance.describe())


if __name__ == "__main__":
    main()
