"""Check whether the small double wave persists after 2010 in the same W2 passband."""

import numpy as np
import pandas as pd

from retrieve import ROOT
from wise import SEED, fit, series, visit


def summary():
    d = pd.read_csv(ROOT / "neowise.csv")
    rows = []
    stats = []
    for (src, band), g in d.groupby(["source", "band"]):
        for season, block in g.groupby("season"):
            v = visit(block)
            if len(v) < 7:
                continue
            t, y, e = series(v)
            b, _cov, _, _ = fit(t, y, e, order=2)
            a, s, c, z = b[1:] / b[0]
            rows.append(
                {
                    "source": src,
                    "band": band,
                    "season": season,
                    "mjd": block.mjd.mean(),
                    "n": len(t),
                    "cos1": a,
                    "sin1": s,
                    "cos2": c,
                    "sin2": z,
                }
            )
    coeff = pd.DataFrame(rows)
    coeff.to_csv(ROOT / "late_coefficients.csv", index=False, float_format="%.10g")
    for (name, band), g in coeff.groupby(["source", "band"]):
        rng = np.random.default_rng(SEED + band)
        v = g[["cos1", "sin1", "cos2", "sin2"]].to_numpy()
        angles = rng.random((39999, len(v))) * 2 * np.pi
        for h in (1, 2):
            u = v[:, 2 * h - 2] + 1j * v[:, 2 * h - 1]
            control = (u * np.exp(1j * h * angles)).mean(axis=1)
            observed = np.mean(u)
            # Fixed direction for the second harmonic is negative cosine, the
            # expected minimum at conjunction. Also report an arbitrary phase test.
            stats.append(
                {
                    "source": name,
                    "band": band,
                    "harmonic": h,
                    "seasons": len(v),
                    "cosine": observed.real,
                    "cos_err": u.real.std(ddof=1) / np.sqrt(len(u)),
                    "sine": observed.imag,
                    "sin_err": u.imag.std(ddof=1) / np.sqrt(len(u)),
                    "amplitude": abs(observed),
                    "peak": (np.angle(observed) / (2 * np.pi) % 1) / h,
                    "random_angle_p": (1 + sum(abs(control) >= abs(observed))) / 40000,
                    "negative_cos_p": (1 + sum(control.real <= observed.real)) / 40000
                    if h == 2
                    else np.nan,
                }
            )
    summary = pd.DataFrame(stats)
    summary.to_csv(ROOT / "coherence.csv", index=False, float_format="%.10g")
    print(summary.round(5).to_string(index=False))


if __name__ == "__main__":
    summary()
