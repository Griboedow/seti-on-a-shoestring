"""Harmonic fits and sensitivity estimates on independent WISE scans."""

import numpy as np
import pandas as pd
from scipy.stats import t as student

from prepare import ROOT, TARGET
from shared import INJECT, MAG, MEANS, PK, save


def mad(u):
    v = np.asarray(u, dtype=float)
    return 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) else np.nan


def scans(phot):
    # Unweighted mean in a repeated scan. Compute circular phase means.
    q = phot.copy()
    phi = 2 * np.pi * q.phase
    q["c"] = np.cos(phi)
    q["s"] = np.sin(phi)
    keys = ["run", "band", "method", "designation", "scan_id"]
    z = (
        q.groupby(keys, sort=False)[
            ["c", "s", "flux", "flux_added", "x", "y", "mag", "sat_core"]
        ]
        .mean()
        .reset_index()
    )
    return z.assign(phase=np.mod(np.arctan2(z.s, z.c) / (2 * np.pi), 1)).drop(
        columns=["c", "s"]
    )


def coeff(x, y):
    b = np.linalg.lstsq(x, y, rcond=None)[0]
    return np.r_[b[0], b[1:3] / b[0]]


def fit(df):
    u = df.iloc[0]
    phi = df.phase.values
    f = df.flux.values
    n = len(f)
    order = np.sort(phi)
    gap = np.max(np.diff(np.r_[order, order[0] + 1]))
    d = {
        "run": u.run,
        "band": u.band,
        "method": u.method,
        "designation": u.designation,
        "mag": u.mag,
        "n": n,
        "gap": gap,
        "usable": (n >= 8 and gap <= 0.40),
        "close": abs(u.mag - MAG[u.band]) <= 0.5,
        "mean_sat": np.mean(df.sat_core),
    }
    if not d["usable"]:
        return d
    pk = PK[u.run]
    delta = 2 * np.pi * (phi - pk)
    x = np.column_stack([np.ones(n), np.cos(delta), np.sin(delta)])
    mean, c, s = coeff(x, f)
    assert np.isfinite(mean + c + s)
    jack = np.array([coeff(np.delete(x, j, axis=0), np.delete(f, j)) for j in range(n)])
    e_c, e_s = jack[:, 1:].std(axis=0) * np.sqrt(n - 1)
    plus = coeff(x, df.flux_added.values)[1]
    coordinates = df[["x", "y"]].values
    predictor = np.column_stack((x, (coordinates - coordinates.mean(axis=0)) / 500.0))
    plane = coeff(predictor, f)[1]
    pred = INJECT[u.run, u.band]
    d.update(
        mean=mean,
        cosine=c,
        sine=s,
        cosine_err=e_c,
        sine_err=e_s,
        amp=np.hypot(c, s),
        peak=(pk + np.arctan2(s, c) / (2 * np.pi)) % 1,
        loo_min=jack[:, 1].min(),
        loo_max=jack[:, 1].max(),
        plane=plane,
        injected_total=plus,
        response=(plus - c) / pred,
        pred=pred,
        rms=np.std(f / mean - 1 - x[:, 1:] @ [c, s], ddof=3),
    )
    return d


def summary(df):
    t = df.loc[df.designation.eq(TARGET)].iloc[0]
    ref = df.loc[~df.designation.eq(TARGET) & df.usable]
    sub = ref[ref.close]
    d = {
        "run": t.run,
        "band": t.band,
        "method": t.method,
        "n": t.n,
        "nctrl": len(ref),
        "nmatch": len(sub),
    }
    if not t.usable or not len(ref):
        return d
    offset = ref.cosine.median()
    spread = mad(ref.cosine)
    matched = mad(sub.cosine)
    response = ref.response.median()
    err = max(t.cosine_err, spread, matched if len(sub) >= 5 else 0)
    m = MEANS[t.run, t.band]
    upper = (t.cosine + student.ppf(0.95, t.n - 3) * err + abs(offset)) / response
    d.update(
        cosine=t.cosine,
        sine=t.sine,
        peak=t.peak,
        amp=t.amp,
        err_jack=t.cosine_err,
        ctrl_median=offset,
        ctrl_mad=spread,
        match_mad=matched,
        err=err,
        inj_median=response,
        inj_min=ref.response.min(),
        inj_max=ref.response.max(),
        positive=(ref.injected_total > 0).sum(),
        above_target=(ref.injected_total > t.cosine).sum(),
        raw_above=(ref.cosine > t.cosine).sum(),
        ctrl_min=ref.cosine.min(),
        ctrl_max=ref.cosine.max(),
        injected_min=ref.injected_total.min(),
        injected_max=ref.injected_total.max(),
        signed_mJy=t.cosine * m,
        sine_mJy=t.sine * m,
        err_mJy=err * m,
        upper_mJy=upper * m,
        predicted_mJy=t.pred * m,
        pred_sigma=(t.pred - t.cosine) / err,
        plane_mJy=t.plane * m,
        loo_min_mJy=t.loo_min * m,
        loo_max_mJy=t.loo_max * m,
    )
    return d


def main():
    phot = pd.read_csv(ROOT / "photometry.csv")
    scan = scans(phot)
    target = scan.loc[scan.designation.eq(TARGET)].copy()
    save(target, "target_scans.csv")
    allstars = pd.DataFrame(
        [fit(df) for _, df in scan.groupby(["run", "band", "method", "designation"])]
    )
    # This sensitivity check removes only the target's flagged neighbor.
    # Calibration and controls are the same as in the main reduction.
    same = allstars[allstars.method.eq("primary") & ~allstars.designation.eq(TARGET)]
    allstars = pd.concat(
        [allstars, same.assign(method="no_neighbor")], ignore_index=True
    )
    save(allstars, "harmonics.csv")
    t = pd.DataFrame(
        [summary(df) for _, df in allstars.groupby(["run", "band", "method"])]
    )
    save(t, "sensitivity.csv")
    print(
        t[
            [
                "run",
                "band",
                "method",
                "n",
                "nctrl",
                "nmatch",
                "signed_mJy",
                "sine_mJy",
                "err_mJy",
                "upper_mJy",
                "predicted_mJy",
                "pred_sigma",
                "plane_mJy",
                "loo_min_mJy",
                "loo_max_mJy",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
