"""Score uncertain two-coordinate forecasts and check files against the frozen data."""

import numpy as np
import pandas as pd

from compare import MODELS, fit, read
from design import COLUMNS, ROOT


def score(d, D):
    rows = []
    for key in d.night.unique():
        test = d.night.eq(key).to_numpy()
        take = d["sample"].eq("other").to_numpy() & ~test
        for model in MODELS:
            _, cov, _, dx, _ = fit(d, D, model, take)
            Q = D.reshape(-1, 2, len(COLUMNS))[test].mean(axis=0)
            # Conditional prediction covariance plus uncertainty on a group mean.
            # Group-balanced fitting inflates each per-position variance by n.
            V = Q @ cov @ Q.T + np.diag(
                np.mean(d.loc[test, ["sig_ra", "sig_dec"]].to_numpy() ** 2, axis=0)
            )
            v = dx[test].mean(axis=0)
            chi2 = v @ np.linalg.solve(V, v)
            rows.append(
                {
                    "night": key,
                    "model": model,
                    "sample": d.loc[test, "sample"].iloc[0],
                    "east": v[0],
                    "north": v[1],
                    "var_e": V[0, 0],
                    "cov_en": V[0, 1],
                    "var_n": V[1, 1],
                    "nominal_distance": np.sqrt(chi2),
                    "log_score": -0.5
                    * (chi2 + np.linalg.slogdet(V)[1] + 2 * np.log(2 * np.pi)),
                }
            )
    return pd.DataFrame(rows)


def run():
    d, D = read()
    assert d["sample"].value_counts().to_dict() == {"other": 77, "Mayall": 4, "T12": 2}
    assert d.night.nunique() == 26
    m = pd.read_csv(ROOT / "measurements.csv")
    assert m.filename.nunique() == 4
    np.testing.assert_allclose(
        m[["jpl_ra", "jpl_dec"]],
        d.loc[d["sample"] == "Mayall", ["jpl_ra", "jpl_dec"]],
        atol=1e-8,
    )
    assert (m.peak_snr > 10).all() and (m.n_used >= 16).all()
    assert np.all(np.hypot(m.moffat_e - m.jpl_ra, m.moffat_n - m.jpl_dec) < 0.01)
    assert len(pd.read_csv(ROOT / "ps1_screen.csv")) == 14
    assert pd.read_csv(ROOT / "decam.csv").local_contrast.iloc[0] < 2
    checks = pd.read_csv(ROOT / "nonlinear.csv")
    assert len(checks) == len(pd.read_csv(ROOT / "fits.csv")) + len(
        pd.read_csv(ROOT / "held_out.csv")
    )
    assert checks.max_change.max() < 0.004
    t = pd.read_csv(ROOT / "clock_control.csv")
    between = t.utc.str.contains("09:5")
    assert between.sum() == 8 and t.loc[between, "radius"].max() < 0.51
    assert t.loc[between, "shift_29s"].min() > 11
    a = score(d, D)
    a.to_csv(ROOT / "forecast.csv", index=False)
    print(
        a.pivot_table(
            index="model", columns="sample", values="log_score", aggfunc="mean"
        ).round(3)
    )
    print("All checks passed.")


if __name__ == "__main__":
    run()
