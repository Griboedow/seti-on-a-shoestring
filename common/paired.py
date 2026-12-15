"""Separately evaluate a single smooth slope across both sides of one masked transit."""

import numpy as np
import pandas as pd

from panels import load
from series import FIELDS, blocks, save, target_quarter
from transplant import arm


def main():
    individual = []
    summary = []
    combined = []
    profiles = []
    for num, early, late in [(10, 2, 3), (15, 9, 10)]:
        q = target_quarter(num)
        panel = load("local", num)
        [(a, b)] = blocks(q.weights[early][2] > 0)
        [(c, d)] = blocks(q.weights[late][0] > 0)
        assert a < b < c < d
        for field in ("PDC", "SAP"):
            frames = []
            scale = q.target[field]["scale"] * 1.0e6 / q.target[field]["med"]
            coeffs = (
                np.array([q.weights[late][0].sum(), -q.weights[early][2].sum()]) / scale
            )
            for ep, j, x, y in [(late, 0, c, d), (early, 2, a, b)]:
                info, tab = arm(q, panel, ep, j, x, y, field, envelope=(a, d))
                summary.append(info)
                individual.extend(tab)
                frames.append(pd.DataFrame(tab).set_index("kic"))
            observed = sum(
                np.array([summary[-2]["observed_ppm"], summary[-1]["observed_ppm"]])
                * coeffs
            )
            expected = sum(
                np.array(
                    [summary[-2]["noiseless_masked"], summary[-1]["noiseless_masked"]]
                )
                * coeffs
            )
            row = {
                "quarter": num,
                "field": field,
                "scale_ppm": scale,
                "slope": info["slope"],
                "observed": observed,
                "noiseless": expected,
            }
            for name in ["quality_change", "masked_change", "gap_response"]:
                values = (
                    frames[0][name] * coeffs[0] + frames[1][name] * coeffs[1]
                ).dropna()
                row["n"] = len(values)
                row[f"{name}_lo"], row[f"{name}_median"], row[f"{name}_hi"] = (
                    np.quantile(values, [0.10, 0.50, 0.90])
                )
            combined.append(row)
            xx = np.arange(len(q.cad))
            valid = q.raw["good"] & ~q.guard
            left = valid & (xx >= a - 73) & (xx <= a - 25)
            right = valid & (xx >= d - 1 + 25) & (xx <= d - 1 + 73)
            ppm = (q.raw[FIELDS[field]] / q.target[field]["med"] - 1) * 1.0e6
            center = np.median(ppm[left])
            pattern = center + (xx - np.median(xx[left])) * info["slope"]
            for k in range(a - 73, d + 73):
                profiles.append(
                    {
                        "quarter": num,
                        "field": field,
                        "cadenceno": q.cad[k],
                        "flux_ppm": ppm[k] if q.raw["valid"][k] else np.nan,
                        "level_ppm": (
                            q.target[field]["trend"][k] / q.target[field]["med"] - 1
                        )
                        * 1.0e6,
                        "line_ppm": pattern[k],
                        "masked": q.raw["occult"][k],
                        "good": q.raw["good"][k],
                        "training": bool(left[k] or right[k]),
                        "earlier": q.weights[early][2, k],
                        "later": q.weights[late][0, k],
                        "resid_ppm": q.target[field]["ppm"][k],
                    }
                )
    s = pd.DataFrame(summary)
    z = pd.DataFrame(combined)
    save(s, "paired_arms.csv")
    save(z, "paired_contrast.csv")
    save(pd.DataFrame(individual), "paired_stars.csv")
    save(pd.DataFrame(profiles), "paired_profiles.csv")
    print(
        s[
            [
                "quarter",
                "field",
                "arm",
                "n_stars",
                "slope",
                "observed_ppm",
                "noiseless_masked",
                "inject_quality_p50",
                "inject_masked_p50",
                "gap_response_p50",
                "remaining_ppm",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
    print(z.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
