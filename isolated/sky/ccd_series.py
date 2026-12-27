"""Re-read one transit at full detector cadence, with baseline and injection trials."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "parallax"))
import ccd

KEY = ["source_id", "transit_id"]


def download(folder):
    ranked = pd.read_csv(folder / "ranked.csv")
    ccd.SCR = folder / "scratch"
    group = ccd.fetch(ranked.source_id.tolist())
    d = fits.getdata(group, 1)
    assert set(d["source_id"]) == set(ranked.source_id)
    cols = {k: d[k].astype("int64") for k in KEY}
    for key in ["af_obs_time", "af_flux", "af_flux_error", "ccd_acq_flags", "phot_ccd_proc_flags"]:
        mat = np.vstack(d[key])
        if "flags" in key:
            mat = mat[:, 1:10]
        assert mat.shape == (len(d), 9)
        for j in range(9):
            cols[key + str(j + 1)] = mat[:, j].astype("int64" if "flags" in key else "float64")
    x = pd.DataFrame(cols).sort_values(KEY)
    assert not x.duplicated(KEY).any()
    x.to_csv(
        folder / "series.csv.gz",
        index=False,
        float_format="%.17g",
        compression={"method": "gzip", "mtime": 0},
    )
    print(group.name, len(d), flush=True)


def matrix(d, key):
    return d[[key + str(j + 1) for j in range(9)]].to_numpy()


def bound(t, f, e, mask, low, cap):
    spans = np.zeros((len(f), 3), dtype=bool)
    depths = np.full((len(f), 3), np.nan)
    for k in range(3):
        part = slice(k, k + 7)
        dt = np.diff(t[:, part], axis=1) * 86400
        use = mask[:, part].all(axis=1) & (np.abs(dt - 4.86) <= 0.15).all(axis=1)
        spans[:, k] = use
        depths[use, k] = 1 - ((f[use, part] + 2 * e[use, part]) / low).max(axis=1)
    best = np.where(spans, depths, -np.inf).max(axis=1)
    best[~spans.any(axis=1)] = np.nan
    return np.minimum(best, cap)


def analyze(d, r):
    (i,) = np.flatnonzero(d.transit_id == r.transit_id)
    t, f, e = [matrix(d, k) for k in ["af_obs_time", "af_flux", "af_flux_error"]]
    acq, proc = [matrix(d, k) for k in ["ccd_acq_flags", "phot_ccd_proc_flags"]]
    valid = np.isfinite(f + e + t) & (f > 0) & (e > 0)
    good = valid & ((acq & 191) == 0) & np.isin(proc, [0, 128])
    near = np.any(abs(t - r.g_obs_time) <= 1, axis=1)
    base = np.flatnonzero(~near & (good.sum(axis=1) >= 6))
    row = {
        "source_id": r.source_id,
        "transit_id": r.transit_id,
        "valid": valid[i].sum(),
        "usable": good[i].sum(),
        "mean_reject": (good[i] & (proc[i] == 128)).sum(),
        "nbase": len(base),
    }
    if len(base) < 15:
        return row
    med = np.array([np.median(f[j, good[j]]) for j in base])
    baseline = np.median(med)
    low = baseline - 3 * 1.4826 * np.median(abs(med - baseline))
    if not low > 0:
        return row
    raw = bound(t, f, e, good, low, r.g_loss)
    strict = bound(t, f, e, good & (proc == 0), low, r.g_loss)
    fake = bound(t, f * (1 - r.g_loss), e, good, low, r.g_loss)
    return dict(
        **row,
        baseline=baseline,
        low=low,
        floor=raw[i],
        strict=strict[i],
        trials=len(base),
        eligible=np.isfinite(raw[base]).sum(),
        false_hits=(raw[base] > 0).sum(),
        injected=(fake[base] > 0).sum(),
        added=((fake[base] > 0) & ~(raw[base] > 0)).sum(),
    )


def evaluate(folder):
    ranked = pd.read_csv(folder / "ranked.csv")
    series = pd.read_csv(folder / "series.csv.gz")
    estimates = [analyze(series[series.source_id == r.source_id], r) for r in ranked.itertuples()]
    z = pd.DataFrame(estimates)
    z.to_csv(folder / "detector.csv", index=False, float_format="%.14g")
    print(z.to_string(index=False))


if __name__ == "__main__":
    folder = (
        HERE.parent / "january"
        if "--january" in sys.argv
        else (HERE.parent / "gaia" if "--targeted" in sys.argv else HERE)
    )
    if "--fetch" in sys.argv:
        download(folder)
    evaluate(folder)
