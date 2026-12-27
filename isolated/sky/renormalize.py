"""Sensitivity to ESA/DPAC/CU5 additional G-CCD errors, with the original flags."""

from pathlib import Path

import numpy as np
import pandas as pd
from ccd_series import analyze

ROOT = Path(__file__).resolve().parent


def run():
    add = pd.read_csv(ROOT / "AdditionalErrorsGccd.csv")
    rows = []
    for w in [ROOT, ROOT.parent / "january", ROOT.parent / "gaia"]:
        series = pd.read_csv(w / "series.csv.gz")
        for r in pd.read_csv(w / "ranked.csv").itertuples():
            d = series[series.source_id == r.source_id].copy()
            base = analyze(d, r)
            for i in range(1, 10):
                k = f"af_flux_error{i}"
                rate = d[f"af_flux{i}"].where(d[f"af_flux{i}"] > 0)
                mag = r.phot_g_mean_mag - 2.5 * np.log10(rate / base["baseline"])
                extra = np.interp(mag, add.gccd_mag, add.AdditionalFluxError)
                d[k] = np.hypot(extra, d[k]).where(d[k] > 0)
            q = analyze(d, r)
            rows.append(
                {
                    "source_id": r.source_id,
                    "quoted": base["floor"],
                    "adjusted": q["floor"],
                    "adjusted_injected": q["injected"],
                    "adjusted_false": q["false_hits"],
                    "trials": q["trials"],
                }
            )
    x = pd.DataFrame(rows)
    x.to_csv(ROOT / "corrected.csv", index=False, float_format="%.14g")
    print(x.round(6).to_string(index=False))


if __name__ == "__main__":
    run()
