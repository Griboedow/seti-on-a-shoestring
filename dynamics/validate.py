"""Block wild bootstrap sensitivity for one specific linear feedback law."""

import numpy as np
import pandas as pd

from rh120 import design, ephemerides, measurements, root, sbdb


def run():
    data = measurements()
    tab = ephemerides()
    D = design(data, tab)
    D2 = design(data, tab, step=2)
    n = data.groupby("night").night.transform("size").to_numpy().repeat(2)
    w = 1 / (data[["sig_ra", "sig_dec"]].to_numpy().ravel() * np.sqrt(n))
    ng = (
        sbdb()
        .loc[lambda t: t.pdes == "2006 RH120", ["A1", "A2", "A3"]]
        .to_numpy()
        .ravel()
        * 1e11
    )
    obs = data[["rra", "rdec"]].to_numpy().ravel()
    y = obs + D[:, 6:9] @ ng
    fit = np.linalg.lstsq(D * w[:, None], y * w, rcond=None)[0]
    fit_coarse = np.linalg.lstsq(
        D2 * w[:, None], (obs + D2[:, 6:9] @ ng) * w, rcond=None
    )[0]
    print("K 3h/6h", fit[-1], fit_coarse[-1])
    rng = np.random.default_rng(5152026)
    group = pd.factorize(data.night)[0].repeat(2)
    windows = data.window.to_numpy().repeat(2)
    # Smooth-model residuals preserve paired RA/Dec, site and within-date correlations.
    X = D[:, :9]
    smooth = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
    residuals = y - X @ smooth
    count = 5000
    sim = (
        rng.choice([-1.0, 1.0], size=(max(group) + 1, count))[group, :]
        * residuals[:, None]
    )
    # The smooth component lies in both column spaces, so it cancels.
    lm = np.linalg.pinv(D * w[:, None]) * w[None, :]
    est_noise = lm[-1] @ sim
    print("est noise quantiles", np.quantile(est_noise, [0.025, 0.5, 0.975]))
    draws = []
    for block in (1, 2, 3, 4):
        sel = windows != block

        def predict(mat):
            return mat[~sel] @ np.linalg.pinv(mat[sel] * w[sel, None]) * w[sel][None, :]

        pred_smooth = predict(X)
        pred_feedback = predict(D)
        smooth_err = sim[~sel] - pred_smooth @ sim[sel]
        feedback_err = sim[~sel] - pred_feedback @ sim[sel]
        signal = D[~sel, 9] - pred_smooth @ D[sel, 9]
        assert np.allclose(D[~sel, 9] - pred_feedback @ D[sel, 9], 0, atol=1.0e-6)
        for k in (0.0, fit[-1], 0.5, 1.0, 2.0):

            def med(error):
                return np.median(np.hypot(error[0::2], error[1::2]), axis=0)

            a = med(smooth_err + signal[:, None] * k)
            b = med(feedback_err)
            draws.append(
                dict(
                    n=count,
                    window=block,
                    injected_K=k,
                    prob_improvement=(b < a).mean(),
                    median_smooth_arcsec=np.median(a),
                    median_feedback_arcsec=np.median(b),
                    median_recovered_K=np.median(est_noise + k),
                    lo_K=np.quantile(est_noise + k, 0.025),
                    hi_K=np.quantile(est_noise + k, 0.975),
                )
            )
    summary = pd.DataFrame(draws)
    print(summary.to_string(index=False))
    summary.to_csv(root / "injection_check.csv", index=False)


if __name__ == "__main__":
    run()
