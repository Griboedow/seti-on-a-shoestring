"""Exploratory trough tests. No Ks normalization or shared maximum required."""

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from limits import Checker
from mixtures import data, grid, refs
from observations import angle, fit, scans
from sources import F0, REPO, ROOT, ratios, save, secondary
from thermal import model


def matched_exposures():
    target = (
        pd.read_csv(REPO / "phase/wise.csv")
        .query("quality and source=='LHS1817' and run=='four' and band>=2")
        .copy()
    )
    f = target.pivot(
        index=["scan_id", "frame_num"],
        columns="band",
        values=["bjd", "zero", "flux", "sigflux"],
    ).dropna()
    scale = F0[2:] * 10.0 ** (-0.4 * f.zero.to_numpy())
    assert len(f) == 13 and np.all(f.bjd.std(axis=1) < 1.0e-9)
    return (
        f.index.get_level_values("scan_id"),
        f.bjd.mean(axis=1).to_numpy(),
        f.flux.to_numpy() * scale,
        f.sigflux.to_numpy() * scale,
    )


def floor_test():
    obs = data()
    d = obs.y[1:4] - obs.y[-3:]
    b = secondary()[-1][2:]
    _, g = grid(count=3201)
    emp = np.array([ratios(r) for _, r in refs().iloc[:35].iterrows()])
    sim = pd.read_csv(ROOT / "draws.csv.gz")
    draws = sim[["M2", "M3", "M4"]].to_numpy() - sim[["C2", "C3", "C4"]].to_numpy() - b
    names, t, F, E = matched_exposures()
    chk = Checker()
    summary = []
    scans_out = []
    for label, compare in [("median", obs.m[None, 1:4]), ("any_control", emp[:, 2:])]:
        S = np.vstack([g[:, 2:], compare])
        S /= S.max(axis=1)[:, None]
        # At phase 0.5 only the total spectrum enters. All grey spectra and
        # any positive combination of the selected red stars are admitted.
        fit0 = linprog(
            S[:, 2],
            A_eq=S[:, :2].T,
            b_eq=d[:2],
            method="highs",
            options={
                "dual_feasibility_tolerance": 1.0e-10,
                "primal_feasibility_tolerance": 1.0e-10,
            },
        )
        assert fit0.success
        w = np.r_[fit0.eqlin.marginals - 1.0e-5, -1.0]
        assert np.all(compare @ w < 0)
        chk.verify(label, np.r_[0.0, 0.0, w])
        model_limit = b[2] + w[:2] @ d[:2]
        slack = -draws @ w
        residual = -(F - b) @ w
        e = np.linalg.norm(E * w, axis=1)
        table = pd.DataFrame({"scan": names, "time": t, "residual": residual, "err": e})
        direct = []
        for scan, r in table.groupby("scan"):
            weights = r.err.to_numpy() ** -2
            ph = angle(np.average(r.time, weights=weights)) / (2 * np.pi)
            row = {
                "case": label,
                "scan": scan,
                "phase": ph,
                "flux_minus_floor_mJy": np.average(r.residual, weights=weights),
                "se_mJy": weights.sum() ** -0.5,
            }
            direct.append(row)
            scans_out.append(row)
        frame = pd.DataFrame(direct)
        x = {
            "case": label,
            "w2": w[0],
            "w3": w[1],
            "upper_floor_mJy": fit0.fun + b[2],
            "cert_floor_mJy": model_limit,
            "trough_W4_mJy": d[2] + b[2],
            "gap_mJy": -d @ w,
            "paired_positive": (slack >= 0.0).mean(),
            "paired_low": np.quantile(slack, 0.025),
            "paired_high": np.quantile(slack, 0.975),
        }
        for width, name in [(0.25, "half"), (0.125, "quarter")]:
            p = frame[abs(frame.phase - 0.5) < width]
            W = p.se_mJy**-2
            x[name + "_n"] = len(p)
            x[name + "_gap_mJy"] = np.average(p.flux_minus_floor_mJy, weights=W)
            x[name + "_se_mJy"] = W.sum() ** -0.5
        summary.append(x)
    save(pd.DataFrame(summary), "trough.csv")
    save(pd.DataFrame(scans_out), "direct.csv")
    save(pd.DataFrame(chk.records), "trough_bounds.csv", "%.17g")
    print(pd.DataFrame(summary).T.to_string())


def neighbours():
    # W4 alone, same scan IDs as the target. Neither stellar colour nor
    # temperature is assumed for the field references.
    ids = scans().query("run=='four' and band==4 and subset=='common'").scan.unique()
    d = (
        pd.read_csv(REPO / "phase/wise.csv")
        .query("run=='four' and band==4 and quality")
        .copy()
    )
    rows = []
    for name, p in d[d.scan_id.isin(ids)].groupby("source"):
        pieces = []
        for scan, r in p.groupby("scan_id"):
            mult = F0[4] * 10.0 ** (-0.4 * r.zero)
            w = (r.sigflux * mult) ** -2
            pieces.append(
                {
                    "scan": scan,
                    "bjd": np.average(r.bjd, weights=w),
                    "flux": np.average(r.flux * mult, weights=w),
                    "err": w.sum() ** -0.5,
                }
            )
        g = pd.DataFrame(pieces)
        pars, cov, chi = fit(g)
        rows.append(
            {
                "source": name,
                "scans": len(g),
                "mean_mJy": pars[0],
                "cosine_mJy": pars[1],
                "sine_mJy": pars[2],
                "cosine_se_mJy": cov[1, 1] ** 0.5,
                "reduced_chi2": chi,
            }
        )
    df = pd.DataFrame(rows)
    print(df.round(4).to_string(index=False))
    save(df, "field_W4.csv")


def jackknife():
    d = scans().query("run=='four' and band>=2 and subset=='common'")
    w = pd.read_csv(ROOT / "trough.csv").query("case=='any_control'").iloc[0]
    rows = []
    for name in ["none", *sorted(d.scan.unique())]:
        pars = np.array([fit(g)[0] for _, g in d[d.scan != name].groupby("band")])
        m, c, s = pars.T
        b = m - c - secondary()[-1][2:]
        row = {
            "deleted": name,
            "ratio": c[0] / c[1],
            "required_T": model().temp(c[0] / c[1]),
            "floor_gap_mJy": b[2] - w.w2 * b[0] - w.w3 * b[1],
        }
        for i, j in enumerate([2, 3, 4]):
            row.update({f"M{j}": m[i], f"C{j}": c[i], f"S{j}": s[i]})
        rows.append(row)
    df = pd.DataFrame(rows)
    save(df, "delete_one.csv")
    print(df.round(4).to_string(index=False))


if __name__ == "__main__":
    floor_test()
    neighbours()
    jackknife()
