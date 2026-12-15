"""Repeat the fixed inequalities on resampled observations and on fit variants."""

import numpy as np
import pandas as pd

from mixtures import data, grid, optimize
from sources import ROOT, save
from thermal import model


def resampling():
    d = pd.read_csv(ROOT / "draws.csv.gz")
    m = pd.read_csv(ROOT / "minima.csv").set_index("case")
    w = (
        pd.read_csv(ROOT / "bounds.csv")
        .set_index("case")
        .loc[m.index, ["w2", "w3", "w4"]]
    )
    result = d[["C2", "C3", "C4"]].to_numpy() @ w.to_numpy().T
    rows = []
    for i, (tag, r) in enumerate(m.iterrows()):
        score = result[:, i]
        rows.append(
            dict(
                case=tag,
                unit=r.unit,
                nominal=r.lower,
                positive_fraction=np.mean(score > 0),
                **dict(
                    zip(
                        ["low", "p16", "median", "p84", "high"],
                        np.quantile(score, [0.025, 0.16, 0.50, 0.84, 0.975]),
                        strict=True,
                    )
                ),
            )
        )
    tab = pd.DataFrame(rows)
    print(tab.round(4).to_string(index=False))
    save(tab, "bound_draws.csv")


def inspect():
    cases = [
        ("primary", {}),
        ("all_scans", {"subset": "all"}),
        ("equal", {"method": "equal"}),
        ("second", {"method": "second"}),
        ("remove_stars", {"method": "subtract_star"}),
        ("catalogue_means", {"catalog": True}),
        ("extra_0.03mag", {"extra_mag": 0.03}),
        ("matching_MG", {"ref": "median_MG"}),
        ("matching_GK", {"ref": "median_GK"}),
    ]
    rows = []
    for tag, kwargs in cases:
        for bands in [(2, 3), (2, 3, 4)]:
            obs = data(bands, **kwargs)
            c = obs.y[-len(bands) :]
            x = c[0] / c[1]
            T = model().temp(x)
            pred = model().spectrum(T)
            info = {
                "case": tag,
                "bands": "".join(map(str, bands)),
                "C2_C3": x,
                "T_hot": T,
                "single_W1": c[1] * pred[1] / pred[3],
                "single_W4": c[1] * pred[4] / pred[3],
            }
            for name, opt in [
                ("grey", {}),
                ("dust", {"low": 100.0, "high": 1800.0}),
                ("narrow", {"low": 200.0, "high": 1500.0}),
            ]:
                best, _, _ = optimize(obs, *grid(**opt))
                info[name] = best["distance"]
            rows.append(info)
    tab = pd.DataFrame(rows)
    save(tab, "robustness.csv")
    print(tab.round(5).to_string(index=False))


def reference_convention():
    # The official 2MASS Ks RSR includes the wavelength weighting already.
    # Compare with applying another factor of wavelength to the SVO table.
    T = np.array([300.0, 382.0, 582.0, 710.0, 844.0, 1068.646, 1500.0, 1800.0, 3220.0])
    rows = []
    for old in [False, True]:
        g = model(legacy_ks=old)
        obs = data()
        a = obs.y[-3:]
        hot = g.temp(a[0] / a[1])
        F = g.spectrum(hot)
        amp = F[0] / F[3] * a[1]
        rho = []
        for lim in [{}, {"low": 100.0, "high": 1800.0}]:
            t = grid(**lim)[0]
            rho.append(optimize(obs, t, g.evaluate(t))[0]["distance"])
        r = {
            "response": "extra_lambda" if old else "irsa",
            "Ks_cos_mJy": amp,
            "rho": rho[0],
            "rho_dust": rho[1],
        }
        r.update(
            {
                f"Ks_{theta:g}K": v
                for theta, v in zip(T, g.evaluate(T)[:, 0], strict=True)
            }
        )
        rows.append(r)
    tab = pd.DataFrame(rows)
    save(tab, "reference.csv")
    print(tab.T.to_string())


if __name__ == "__main__":
    resampling()
    inspect()
    reference_convention()
