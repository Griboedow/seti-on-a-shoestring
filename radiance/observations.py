"""Simultaneous WISE fits in nominal Vega-system mJy. Preserve weak W4 points."""

import numpy as np
import pandas as pd

from sources import F0, INEP, REPO, save


def angle(t, p=INEP.period, t0=INEP.epoch):
    return 2 * np.pi * ((np.asarray(t) - t0) / p % 1.0)


def scans():
    d = (
        pd.read_csv(REPO / "phase/wise.csv")
        .query("quality and source=='LHS1817'")
        .copy()
    )
    d["scale"] = F0[d.band.to_numpy()] * 10 ** (-0.4 * d.zero)
    d["mJy"] = d.scale * d.flux
    d["err"] = d.scale * d.sigflux
    result = []
    for run, h in d.groupby("run"):
        pair = (
            h[h.band.isin([2, 3, 4])].groupby(["scan_id", "frame_num"]).band.nunique()
        )
        matched = set(pair[pair == (3 if run == "four" else 2)].index)
        for label in ["common", "all"]:
            use = (
                h
                if label == "all"
                else h[[i in matched for i in zip(h.scan_id, h.frame_num, strict=True)]]
            )
            for (scan, j), g in use.groupby(["scan_id", "band"]):
                w = 1 / g.err**2
                t = np.average(g.bjd, weights=w)
                result.append(
                    {
                        "run": run,
                        "subset": label,
                        "band": j,
                        "scan": scan,
                        "bjd": t,
                        "phase": angle(t) / (2 * np.pi),
                        "frames": len(g),
                        "flux": np.average(g.mJy, weights=w),
                        "err": w.sum() ** -0.5,
                        "sat": g.sat.max(),
                    }
                )
    return pd.DataFrame(result)


def design(a, n=1):
    return np.column_stack(
        [np.ones(len(a))]
        + [fun(k * a) for k in range(1, n + 1) for fun in [np.cos, np.sin]]
    )


def fit(g, n=1, weighted=True, y=None):
    if y is None:
        y = g.flux.to_numpy()
    a = angle(g.bjd)
    X = design(a, n)
    e = g.err.to_numpy() if weighted else np.ones(len(g))
    A = X / e[:, None]
    coeff = np.linalg.lstsq(A, y / e, rcond=None)[0]
    chi = np.sum(((y - X @ coeff) / e) ** 2) / (len(g) - len(coeff))
    cov = np.linalg.inv(A.T @ A) * (max(1.0, chi) if weighted else chi)
    return coeff[:3], cov[:3, :3], chi


def starlight(g):
    # Fixed stellar light modulation. At W3 and W4 the fractional W2 terms
    # are a sensitivity scale only. No mid-infrared stellar model is fitted.
    j = g.band.iloc[0]
    band = (
        pd.read_csv(REPO / "tides/models_orbit.csv")
        .query("case=='adopted' and band=='W2'")
        .iloc[0]
    )
    c = band[["C1", "S1", "C2", "S2", "C3", "S3", "C4", "S4"]].to_numpy(dtype=float)
    flux = F0[j] * 10 ** (-0.4 * np.array([0, 7.99, 7.840, 7.711, 7.541])[j])
    return flux * 1.0e-6 * (design(angle(g.bjd), 4)[:, 1:] @ c)


def collect(d):
    rows = []
    for (run, label, j), g in d.groupby(["run", "subset", "band"]):
        for method in ["primary", "equal", "second", "subtract_star"]:
            y = g.flux.to_numpy().copy()
            if method == "subtract_star":
                y -= starlight(g)
            c, Q, x = fit(
                g, n=2 if method == "second" else 1, weighted=method != "equal", y=y
            )
            row = {
                "run": run,
                "subset": label,
                "band": j,
                "method": method,
                "scans": len(g),
                "frames": g.frames.sum(),
                "redchi": x,
                "intercept": c[0],
                "cosine": c[1],
                "sine": c[2],
                "amplitude": np.hypot(*c[1:]),
                "peak": np.arctan2(c[2], c[1]) / (2 * np.pi),
            }
            for i, v in enumerate("MCS"):
                row["se_" + v] = Q[i, i] ** 0.5
                for m, w in enumerate("MCS"):
                    if m >= i:
                        row["cov_" + v + w] = Q[i, m]
            rows.append(row)
    return pd.DataFrame(rows)


def resample(d):
    use = d.query("run=='four' and subset=='common' and band>=2").sort_values("scan")
    clk = pd.read_csv(REPO / "epoch/rv.csv.gz")
    rng = np.random.default_rng(70620)
    n = use.scan.nunique()
    assert n == 12
    w = rng.multinomial(n, np.ones(n) / n, size=len(clk))
    good = (w > 0).sum(axis=1) >= 6
    w = w[good]
    o = clk[good]
    sample = {"draw": o.index, "nscans": (w > 0).sum(axis=1)}
    for j, g in use.groupby("band"):
        assert list(g.scan) == sorted(use.scan.unique())
        # Exact phase of every observation for every velocity-clock realization.
        t = g.bjd.to_numpy()
        a = angle(t[None, :], o.period.to_numpy()[:, None], o.epoch.to_numpy()[:, None])
        X = np.stack([np.ones_like(a), np.cos(a), np.sin(a)], axis=-1)
        W = (w / g.err.to_numpy() ** 2)[:, None, :] * X.transpose(0, 2, 1)
        y = g.flux.to_numpy()[:, None]
        c = np.linalg.solve(W @ X, W @ y)[:, :, 0]
        for k, key in enumerate("MCS"):
            sample[key + str(j)] = c[:, k]
    return pd.DataFrame(sample)


def main():
    d = scans()
    f = collect(d)
    sim = resample(d)
    save(d, "scans.csv", "%.15g")
    save(f, "fits.csv")
    save(sim, "draws.csv.gz", "%.11g")
    target = f.query("run=='four' and subset=='common'")
    print(
        target[
            [
                "band",
                "method",
                "scans",
                "frames",
                "intercept",
                "se_M",
                "cosine",
                "se_C",
                "sine",
                "se_S",
                "amplitude",
                "peak",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print("Paired draws", len(sim))
    print(sim.quantile([0.025, 0.16, 0.50, 0.84, 0.975]).round(4).to_string())
    print(
        f.query("subset=='all' and method=='primary'")[
            ["run", "band", "intercept", "cosine", "se_C", "sine", "se_S", "amplitude"]
        ]
        .round(5)
        .to_string(index=False)
    )
    print("Angle coherence, measured peak cycles")
    print(target.query("method=='primary'").peak.to_numpy())
    print("Empirical correlation")
    print(sim[["M2", "M3", "M4", "C2", "C3", "C4"]].corr().round(3).to_string())


if __name__ == "__main__":
    main()
