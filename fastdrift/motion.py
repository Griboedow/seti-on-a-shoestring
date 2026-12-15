"""Conditional kinematic and frequency-census checks, with no spectral tuning."""

import numpy as np
import pandas as pd

from clock import SCANS, get_subset
from fetch import ROOT

C = 299792.458


def motion():
    p = pd.read_csv(ROOT / "profiles.csv").query("candidate=='mlc1'").copy()
    inj = pd.read_csv(ROOT / "conditional_injections.csv")
    scan = pd.read_csv(ROOT.parent / "ridges" / "crosscheck.csv")
    selected = scan[(scan.candidate == "mlc1") & scan.scan.isin([0, 2, 4])]
    obs = SCANS.iloc[selected.other_scan.to_numpy()]
    hz = selected.mid_MHz.iloc[0] * 1e6
    p["observer_hz_s"] = obs.aobs.to_numpy() * hz / C
    p["intrinsic_drift_hz_s"] = p.slope - p.observer_hz_s
    p["apparent_acceleration_ms2"] = -1000 * C * p.intrinsic_drift_hz_s / hz
    cols = [
        "scan",
        "t",
        "slope",
        "observer_hz_s",
        "intrinsic_drift_hz_s",
        "apparent_acceleration_ms2",
        "unswept_fwhm_hz",
    ]
    out = p[cols].copy()
    broad = inj[~(inj.truth == "unresolved")]
    for col in ["slope_error", "fwhm"]:
        for percentile in [0.025, 0.975]:
            out[f"{col}_q{percentile}"] = (
                broad.groupby("scan")[col].quantile(percentile).to_numpy()
            )
    out["max_unresolved_fwhm_hz"] = (
        inj.query("truth=='unresolved'").groupby("scan").fwhm.max().to_numpy()
    )
    out.to_csv(ROOT / "motion.csv", index=False, float_format="%.8f")
    t = p.t.to_numpy()
    w = (t[1] - t[0]) / (t[2] - t[0])
    contrast = np.array([-(1 - w), 1.0, -w])
    mid_error = contrast @ p.intrinsic_drift_hz_s.to_numpy()
    sims = (
        broad.pivot(index="replicate", columns="scan", values="slope_error").to_numpy()
        @ contrast
    )
    print(out.round(5).to_string(index=False))
    pd.DataFrame(
        [
            {
                "weight_last": w,
                "contrast_hz_s": mid_error,
                "min_period_s": 2 * (t[2] - t[0]),
                "q025_error": np.quantile(sims, 0.025),
                "q975_error": np.quantile(sims, 0.975),
                "n_synthetic": len(sims),
                "n_synthetic_ge": np.sum(sims >= mid_error),
                "max_synthetic_error": sims.max(),
            }
        ]
    ).to_csv(ROOT / "curvature.csv", index=False, float_format="%.8f")


def frequency_context():
    d = get_subset()
    out = []
    for name, f in [
        ("mlc1", 1188537796),
        ("mlc2", 1347862003),
        ("mlc2_carrier", 1347834353),
    ]:
        for radius in [250, 3000, 12000, 50000, 100000]:
            s = d[abs(d.freq - f) < radius]
            out.append(
                {
                    "candidate": name,
                    "center_hz": f,
                    "radius_hz": radius,
                    "hits": len(s),
                    "n_scans": s.scan.nunique(),
                    "above_03": int((abs(s.drift) > 0.3).sum()),
                    "above_07": int((abs(s.drift) > 0.7).sum()),
                }
            )
    pd.DataFrame(out).to_csv(ROOT / "occurrences.csv", index=False)
    census = pd.read_csv(ROOT / "clock_census.csv")
    local = d[abs(d.freq - 1347834353) < 220000].merge(census, on="scan")
    local["order"] = np.rint(local.freq / local.step).astype(int)
    local["residual_hz"] = local.freq - local.order * local.step
    local["drift_residual_hz_s"] = local.drift - local.order * local.step_rate
    common = local[
        (abs(local.residual_hz) < 10) & (abs(local.drift_residual_hz_s) < 0.04)
    ]
    common.to_csv(ROOT / "nearby_clock_hits.csv", index=False, float_format="%.10f")
    print("Matching local hits within 10 Hz", len(common))
    # Frequency controls at each rigidly predicted sideband.
    triplet = pd.read_csv(ROOT / "triplet.csv")
    p = triplet.pivot(index="scan", columns="order", values="mid_offset_hz")
    q = triplet.pivot(index="scan", columns="order", values="slope_offset_hz_s")
    t = pd.DataFrame(
        {
            "symmetry_error_hz": (p[48749] + p[48751]) / 2 - p[48750],
            "half_separation_error_hz": (p[48751] - p[48749]) / 2,
            "rate_spread_hz_s": q.max(axis=1) - q.min(axis=1),
        }
    )
    t.to_csv(ROOT / "symmetry.csv", float_format="%.8f")


if __name__ == "__main__":
    motion()
    frequency_context()
