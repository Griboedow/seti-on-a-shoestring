"""Unclipped line profiles for the five moving-clock positive controls."""

import numpy as np
import pandas as pd

from kinematics import inspect, line
from matched import whiten
from predict import REL_TIME, ROOT, STEP
from retrieve import FORECAST, raw


def main():
    anchors = pd.read_csv(ROOT / "anchors.csv")
    rows = []
    profiles = []
    for r in FORECAST[FORECAST.kind == "known"].itertuples():
        f, p, _ = raw(r.block, r.visit)
        q = anchors[anchors.visit == r.visit]
        velocity = (q.rate_hz_s / q.mid_hz * r.mid_hz).to_numpy()
        best, _, _ = inspect(p, r.mid_hz, r.rate_hz_s, 5.0, f[0], velocity)
        xi = (r.mid_hz - f[0] + r.rate_hz_s * REL_TIME) / STEP
        offsets = np.arange(-120, 121)
        y = line(p, xi[:, None] + offsets[None, :] / STEP).astype("f8")
        y = y / np.median(y, axis=1, keepdims=True) - 1
        z = y.mean(axis=0)
        # The clipped detector is deliberately robust against very strong power.
        # Check whether clipping erased the entire neighborhood in any row.
        ix = np.rint(xi).astype(int)[:, None] + np.arange(-19, 20)
        cols = np.take_along_axis(whiten(p), ix, axis=1)
        flat = int(np.sum(np.ptp(cols, axis=1) == 0))
        peaks = np.take_along_axis(p, ix, axis=1).argmax(axis=1) - 19
        actual = f[np.rint(xi).astype(int) + peaks] - r.mid_hz
        rate, intercept = np.polyfit(REL_TIME, actual, 1)
        rows.append(
            {
                "name": r.name,
                "visit": r.visit,
                "mid_hz": r.mid_hz,
                "predicted_rate": r.rate_hz_s,
                "raw_peak_offset_hz": offsets[z.argmax()],
                "raw_peak": z.max(),
                "flat_rows_after_clipping": flat,
                "raw_row_peak_rate": rate,
                "raw_row_peak_intercept_hz": intercept,
                "fitted_rate": best["free_rate"] if flat < 16 else np.nan,
                "fit_offset_hz": best["free_offset_hz"] if flat < 16 else np.nan,
            }
        )
        for hz, mean, med in zip(offsets, z, np.median(y, axis=0)):
            profiles.append(
                {
                    "name": r.name,
                    "visit": r.visit,
                    "offset_hz": hz,
                    "mean": mean,
                    "median": med,
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "clock_fits.csv", index=False, float_format="%.8f")
    pd.DataFrame(profiles).to_csv(
        ROOT / "clock_profiles.csv", index=False, float_format="%.8f"
    )
    print(df.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
