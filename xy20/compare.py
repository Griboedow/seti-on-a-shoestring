"""Offline orbit comparison with independent site-date holdouts and timing sensitivity."""

import numpy as np
import pandas as pd

from design import COLUMNS, NOMINAL, ROOT

MODELS = {
    "gravity": list(range(6)),
    "normal": [*range(6), 8],
    "steady": list(range(9)),
    "drift": list(range(10)),
    "phase": [*range(9), 10, 11],
}


def read():
    d = pd.read_csv(ROOT / "positions.csv", dtype={"station": str})
    X = pd.read_csv(ROOT / "design.csv")[COLUMNS].to_numpy()
    assert X.shape == (len(d) * 2, len(COLUMNS))
    return d, X


def fit(d, D, model, take, balanced=True):
    """Solve for absolute RTN coefficients around JPL #25's nonzero force."""
    cols = MODELS[model]
    X = D[:, cols]
    y = d[["jpl_ra", "jpl_dec"]].to_numpy().ravel() + D[:, 6:9] @ NOMINAL
    n = d.groupby("night").night.transform("size").to_numpy()
    s = d[["sig_ra", "sig_dec"]].to_numpy().ravel()
    w = 1 / (s * np.sqrt(n.repeat(2))) if balanced else 1 / s
    use = np.asarray(take).repeat(2)
    B = X[use] * w[use, None]
    R = np.linalg.pinv(B)
    assert np.linalg.matrix_rank(B) == len(cols)
    pars = np.zeros(len(COLUMNS))
    pars[cols] = R @ (y[use] * w[use])
    res = (y - D @ pars).reshape(-1, 2)
    g = d.night.to_numpy().repeat(2)[use]
    group_res = (res.ravel() * w)[use]
    scores = np.array([R[:, g == key] @ group_res[g == key] for key in np.unique(g)])
    G = len(scores)
    sandwich = (scores.T @ scores) * G / (G - 1) * (len(B) - 1) / (len(B) - len(cols))
    # Conventional and cluster-robust coefficient diagnostics are model conditional.
    cov = np.zeros((len(COLUMNS), len(COLUMNS)))
    cov[np.ix_(cols, cols)] = R @ R.T
    se = np.zeros(len(COLUMNS))
    se[cols] = np.sqrt(np.diag(sandwich))
    return pars, cov, se, res, np.linalg.cond(B)


def score(dx):
    lengths = np.linalg.norm(dx, axis=1)
    return {
        "mean_e": dx[:, 0].mean(),
        "mean_n": dx[:, 1].mean(),
        "rms": np.sqrt(np.mean(lengths**2)),
        "median": np.median(lengths),
    }


def comparison(d, D):
    rows = []
    for balanced in (True, False):
        for name in MODELS:
            for train in (
                ["other"],
                ["other", "T12"],
                ["other", "Mayall"],
                ["other", "T12", "Mayall"],
            ):
                tr = d["sample"].isin(train).to_numpy()
                b, cov, se, dx, cond = fit(d, D, name, tr, balanced)
                r = {
                    "model": name,
                    "balanced": balanced,
                    "train": "+".join(train),
                    "n_training": tr.sum(),
                    "condition": cond,
                }
                r.update(zip(COLUMNS, b, strict=True))
                for i, p in enumerate(COLUMNS[6:], 6):
                    r["formal_" + p] = np.sqrt(cov[i, i])
                    r["cluster_" + p] = se[i]
                for sub in ("T12", "Mayall", "other"):
                    mask = (d["sample"] == sub).to_numpy()
                    r.update({sub + "_" + k: v for k, v in score(dx[mask]).items()})
                    mean_projection = D.reshape(-1, 2, len(COLUMNS))[mask].mean(axis=0)
                    pred = mean_projection @ cov @ mean_projection.T
                    r[sub + "_pred_e"] = np.sqrt(pred[0, 0])
                    r[sub + "_pred_n"] = np.sqrt(pred[1, 1])
                rows.append(r)
    return pd.DataFrame(rows)


def cv(d, D):
    rows = []
    for coverage in ("other", "catalog", "complete"):
        keep = {
            "other": d["sample"] == "other",
            "catalog": d["sample"] != "Mayall",
            "complete": np.ones(len(d), bool),
        }[coverage]
        for group in ("night", "station"):
            for key in d.loc[keep, group].unique():
                test = ((d[group] == key) & keep).to_numpy()
                mask = np.asarray(keep) & ~test
                for name in MODELS:
                    b, _cov, _se, dx, cond = fit(d, D, name, mask)
                    r = dict(
                        coverage=coverage,
                        by=group,
                        omitted=key,
                        model=name,
                        n_test=test.sum(),
                        condition=cond,
                        **score(dx[test]),
                    )
                    r.update(zip(COLUMNS, b, strict=True))
                    r.update(
                        {
                            "T12_" + k: v
                            for k, v in score(dx[d["sample"] == "T12"]).items()
                        }
                    )
                    rows.append(r)
    return pd.DataFrame(rows)


def sensitivity(d, D):
    m = d["sample"].eq("Mayall").to_numpy()
    img = pd.read_csv(ROOT / "images.csv", dtype={"station": str})
    plate = pd.read_csv(ROOT / "measurements.csv").merge(
        img, on=["filename", "jd"], validate="one_to_one"
    )
    vel = plate[["dra", "ddec"]].to_numpy() / 3600
    assert np.allclose(plate.jd, d.loc[m, "jd"], atol=1e-8, rtol=0.0)
    rows = []
    for clock in ("header", "MJDSTART", "free_along_track"):
        for name in MODELS:
            for take in (False, True):
                tr = d["sample"].eq("other") | (take & d["sample"].eq("T12"))
                _, _, _, dx, _ = fit(d, D, name, tr)
                delta = dx[m]
                if clock == "MJDSTART":
                    delta = delta - vel * plate.start_lag_s.to_numpy()[:, None]
                if clock == "free_along_track":
                    lag = (delta * vel).sum(axis=1) / (vel * vel).sum(axis=1)
                    delta = delta - vel * lag[:, None]
                rows.append(
                    dict(timing=clock, model=name, include_T12=take, **score(delta))
                )
    return pd.DataFrame(rows)


def summary(cv_table):
    rows = []
    for (coverage, by), g in cv_table.groupby(["coverage", "by"]):
        a = g.pivot(index="omitted", columns="model", values="rms")
        for model in MODELS:
            v = a[model]
            rows.append(
                {
                    "coverage": coverage,
                    "by": by,
                    "model": model,
                    "groups": len(v),
                    "median_rms": v.median(),
                    "mean_rms": v.mean(),
                    "combined_rms": np.sqrt(np.mean(v**2)),
                    "max_rms": v.max(),
                    "smaller_than_steady": (v < a.steady).sum(),
                }
            )
    return pd.DataFrame(rows)


def run():
    d, D = read()
    a = comparison(d, D)
    c = cv(d, D)
    s = sensitivity(d, D)
    metrics = summary(c)
    for name, obj in [("fits", a), ("held_out", c), ("timing", s), ("scores", metrics)]:
        obj.to_csv(ROOT / (name + ".csv"), index=False)
    print(
        a.loc[
            a.balanced,
            [
                "model",
                "train",
                "A3",
                "A3_drift",
                "cluster_A3_drift",
                "T12_rms",
                "Mayall_rms",
            ],
        ]
        .round(4)
        .to_string(index=False)
    )
    print(metrics.round(4).to_string(index=False))
    print(s.round(4).to_string(index=False))


if __name__ == "__main__":
    run()
