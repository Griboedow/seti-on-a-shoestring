"""Measure agreement of frequency-dependent delay changes in two separate bands."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
TRIALS = 16


def similarity(x, y):
    norm = np.linalg.norm(x, axis=-1) * np.linalg.norm(y, axis=-1)
    return (x * y).sum(axis=-1) / np.where(norm > 0, norm, np.inf)


def measure(beta, total):
    # Axes are visit, low/high, pitch, and sine/cosine coefficient.
    change = beta[1::2] - beta[::2]
    low, high = change[:, 0], change[:, 1]
    matches = similarity(low, high)
    main = matches[:, 0]
    means = matches.mean(axis=0)
    shifted = similarity(low[:, 0], np.roll(high[:, 0], -1, axis=0)).mean()
    n = np.count_nonzero(main)
    k = (main > 0).sum()
    p = binom.sf(k - 1, n, 0.5)
    early = main[: len(main) // 2].mean()
    late = main[len(main) // 2 :].mean()
    passed = (
        p <= 0.01 / total
        and min(early, late) > 0
        and means[0] > max(*means[1:], shifted)
    )
    return {
        "pairs": len(main),
        "nonzero": n,
        "positive": k,
        "p": p,
        "adjusted": min(1, p * total),
        "mean": means[0],
        "early": early,
        "late": late,
        "div12": means[1],
        "div20": means[2],
        "mhz100": means[3],
        "time_shift": shifted,
        "passed": int(passed),
    }, matches


def added(fits, angles, wrong=False):
    # The common shift never reaches the two fitted sinusoid coefficients.
    pair = np.stack((np.cos(angles), -np.sin(angles)), axis=-1)
    projection = fits[..., 3:5] if wrong else fits[..., 1:3]
    return np.einsum("vbphk,vbk->vbph", projection, pair)


def run():
    sample = pd.read_csv(HERE / "sample.csv")
    admitted = sample[sample.eligible == 1]
    scales = {r.star + "_" + r.receiver: r.scale_us for r in admitted.itertuples()}
    rng = np.random.default_rng(7157)
    scores, details, trials = [], [], []
    with np.load(HERE / "fits.npz") as data:
        assert sorted(data.files) == sorted(scales)
        total = len(data.files)
        for key in sorted(scales):
            fit = data[key]
            measured = fit[..., 0]
            result, matches = measure(measured, total)
            scores.append({"system": key, **result})
            for i, (h, a, b, c) in enumerate(matches):
                details.append(
                    {
                        "system": key,
                        "pair": i,
                        "primary": h,
                        "div12": a,
                        "div20": b,
                        "mhz100": c,
                    }
                )
            for i in range(TRIALS):
                phi = rng.uniform(0, 2 * np.pi, (len(fit), 2))
                shared = phi[:, [0, 0]]
                common = added(fit, shared)
                false = added(fit, shared, wrong=True)
                independent = added(fit, phi)
                for label, amp, change in [
                    ("0.1us", 0.1, common),
                    ("0.5us", 0.5, common),
                    ("2us", 2, common),
                    ("median", scales[key], common),
                    ("independent", 2, independent),
                    ("100MHz", 2, false),
                ]:
                    r, _ = measure(measured + amp * change, total)
                    trials.append(
                        {
                            "system": key,
                            "trial": i,
                            "model": label,
                            "passed": r["passed"],
                        }
                    )
    scores = pd.DataFrame(scores).sort_values(["p", "system"])
    print(scores.head(5).to_string(index=False))
    scores.to_csv(HERE / "scores.csv", float_format="%.10g", index=False)
    pd.DataFrame(details).to_csv(
        HERE / "changes.csv", float_format="%.10g", index=False
    )
    recover = pd.DataFrame(trials).pivot_table(
        index="system", columns="model", values="passed", aggfunc="sum"
    )
    print(
        "Recoveries and systems with at least one:",
        pd.concat([recover.sum(), (recover > 0).sum()], axis=1),
    )
    recover.to_csv(HERE / "recovery.csv")
    print("Unique sources", admitted.star.nunique())


if __name__ == "__main__":
    run()
