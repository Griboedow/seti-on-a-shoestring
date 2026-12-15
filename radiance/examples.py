"""Constructive spectra, comparison-star variants and a paired scan sensitivity test."""

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from mixtures import data, grid, optimize, refs
from sources import (
    DMAG,
    F0,
    ROOT,
    WAVES,
    geometric,
    hottest,
    ratios,
    save,
    secondary,
    stars,
)
from thermal import AREF, PREF, mean_power, model


def example(ref="median_bp_rp"):
    obs = data((2, 3), ref=ref)
    r = ratios(refs().loc[ref])
    sb = model()
    th = sb.temp(obs.y[3] / obs.y[4])
    b = obs.y[4] / sb.spectrum(th)[3]
    change = b * sb.spectrum(th)
    rem = obs.y[1:3] - change[2:4] - r[2:4] * (obs.y[0] - change[0])
    out = {
        "template": ref,
        "hot_K": th,
        "b_m2": b * AREF,
        "stationary_net_W2": rem[0],
        "stationary_net_W3": rem[1],
        "simple": False,
    }
    if np.min(rem) <= 0:
        return out

    def residual(t):
        f = sb.spectrum(t)
        net = f[2:4] - r[2:4] * f[0]
        return net[0] - rem[0] / rem[1] * net[1]

    if residual(80.0) * residual(1800.0) > 0:
        return out
    tc = brentq(residual, 80.0, 1800.0)
    sc = sb.spectrum(tc)
    z = rem[1] / (sc[3] - r[3] * sc[0])
    rest = sc * z
    red = obs.y[0] - rest[0] - change[0]
    assert red > 0 and z > 0
    stellar = r * red + secondary()[-1]
    total = stellar + rest + change
    np.testing.assert_allclose(total[[0, 2, 3]], obs.expected[:3], rtol=1.0e-10)
    p = (mean_power(th) * b + mean_power(tc) * z) * PREF
    out.update(
        simple=True,
        cold_K=tc,
        z_m2=z * AREF,
        red_Ks=red,
        power_W=p,
        power_pct=100 * p / geometric()["lum"],
    )
    for j, key in enumerate(WAVES):
        out["star_" + key] = stellar[j]
        out["stationary_" + key] = rest[j]
        out["varying_" + key] = change[j]
        out["mean_" + key] = total[j]
    return out


def economical():
    fits = []
    pieces = []
    for bands in [(2, 3), (2, 3, 4)]:
        label = "".join(map(str, bands))
        for test, par in [
            ("primary", {}),
            ("all_scans", {"subset": "all"}),
            ("catalogue", {"catalog": True}),
        ]:
            obs = data(bands, **par)
            mesh = grid(low=100.0, high=1800.0, count=1401)
            distance = optimize(obs, *mesh)[0]["distance"]
            for box in [0.0, 0.5, 0.75, 1.0, 1.1, 1.2, 1.25, 1.30, 1.5, 2.0]:
                ans = None if distance > box + 1.0e-6 else optimize(obs, *mesh, box=box)
                row = {
                    "case": test,
                    "bands": label,
                    "box": box,
                    "feasible": ans is not None,
                }
                if ans is not None:
                    best, supp, _ = ans
                    row.update(best)
                    for item in supp:
                        pieces.append(dict(case=test, bands=label, box=box, **item))
                    v = [a for a in supp if a["component"] == "variable"]
                    row.update(
                        variable_area=sum(a["area_m2"] for a in v),
                        variable_W1=sum(a["W1_mJy"] for a in v),
                        hot=max(a["temp"] for a in v),
                        cold=min(a["temp"] for a in v),
                    )
                fits.append(row)
    save(pd.DataFrame(fits), "power_fits.csv")
    save(pd.DataFrame(pieces), "examples.csv")


def paired():
    sim = pd.read_csv(ROOT / "draws.csv.gz")
    # Interpolate this diagnostic on a dense temperature grid, while the
    # primary colour inversion uses a direct root and a continuum check.
    T, q = grid(low=80.0, high=1.0e5, count=3201)
    rat = q[:, 2] / q[:, 3]
    assert np.all(np.diff(rat) > 0)
    rng = np.random.default_rng(81516)
    ind = rng.integers(0, 35, size=len(sim))
    R = np.array([ratios(row) for _, row in refs().iloc[:35].iterrows()])[ind]
    star, _ = stars()
    k = F0[0] * np.exp(-DMAG * rng.normal(star.Ksmag, star.e_Ksmag, len(sim)))
    wd = secondary()[-1]
    ratio = sim.C2.to_numpy() / sim.C3.to_numpy()
    sim["T_pair"] = np.interp(ratio, rat, T, left=np.nan, right=np.nan)
    sim["W4_W3"] = sim.C4 / sim.C3
    sim["W2_W3"] = ratio
    sim["hot_W1"] = np.interp(sim.T_pair, T, q[:, 1] / q[:, 3]) * sim.C3
    sim["hot_power_pct"] = (
        np.interp(sim.T_pair, T, mean_power(T) / q[:, 3])
        * sim.C3
        * 100
        * PREF
        / geometric()["lum"]
    )
    sim["anchor_Ks"] = k
    sim["reference_number"] = ind
    # Trough flux and residual after a star-only Ks anchor, with colour draws.
    for j in [2, 3, 4]:
        trough = sim[f"M{j}"] - sim[f"C{j}"]
        sim[f"trough_W{j}"] = trough
        sim[f"residual_W{j}"] = trough - wd[j] - R[:, j] * (k - wd[0])
    edge = geometric()["edge_au"]
    for f in [1, 2, 4]:
        cap = model().colour(hottest(edge, f))
        sim[f"edge_gap_{f}"] = sim.C2 - cap * sim.C3
    summary = []
    for key in [
        "W2_W3",
        "W4_W3",
        "T_pair",
        "hot_W1",
        "hot_power_pct",
        "trough_W2",
        "trough_W3",
        "trough_W4",
        "residual_W2",
        "residual_W3",
        "residual_W4",
        "edge_gap_1",
        "edge_gap_2",
        "edge_gap_4",
    ]:
        use = sim[key].dropna()
        summary.append(
            dict(
                quantity=key,
                n=len(use),
                above_zero=(use > 0).mean(),
                **dict(
                    zip(
                        ["low", "p16", "median", "p84", "high"],
                        np.quantile(use, [0.025, 0.16, 0.50, 0.84, 0.975]),
                        strict=True,
                    )
                ),
            )
        )
    tab = pd.DataFrame(summary)
    print(tab.round(4).to_string(index=False))
    save(tab, "resampling.csv")
    c = sim[["M2", "M3", "M4", "C2", "C3", "C4", "S2", "S3", "S4"]]
    save(c.cov().rename_axis("term").reset_index(), "covariance.csv")
    save(
        sim[
            [
                "draw",
                "T_pair",
                "hot_W1",
                "hot_power_pct",
                "reference_number",
                "anchor_Ks",
                "residual_W2",
                "residual_W3",
                "residual_W4",
            ]
        ],
        "sensitivity.csv.gz",
        "%.10g",
    )


def main():
    df = pd.DataFrame([example(t) for t in refs().index])
    save(df, "two_zones.csv")
    print(df.query("template=='median_bp_rp'").T.to_string())
    print(df.iloc[:35].simple.value_counts())
    print(
        df.iloc[:35][["cold_K", "power_pct", "stationary_net_W2", "mean_W4"]].describe()
    )
    economical()
    paired()


if __name__ == "__main__":
    main()
