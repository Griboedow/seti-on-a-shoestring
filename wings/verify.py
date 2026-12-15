"""Run numerical invariance tests and audit the published scan/measurement tables."""

import argparse
import hashlib

import numpy as np
import pandas as pd
from astropy.wcs import WCS
from scipy.ndimage import spline_filter

from analyze import fit, scans, summary
from extract import HALF, SPACING, detector, fit_cutout, grid, local_model, psf
from prepare import ROOT, SCRATCH, TARGET, field
from shared import INJECT, PK, XX, YY


def synthetic():
    # Deliberately offset the center, add a sky gradient and a close blend.
    z = np.arange(-HALF, HALF + 1) / SPACING
    u, v = np.meshgrid(z, z)
    model = spline_filter(
        np.exp(-0.5 * ((u / 1.03) ** 2 + (v / 0.94) ** 2)) / (2 * np.pi * 1.03 * 0.94)
    )
    x0, y0 = 20.72, 21.22
    xx, yy = 20.86, 21.05
    y, x = np.indices((45, 45))
    flux = 135000.0
    image = (
        98.0
        + 0.1 * x
        + 0.2 * y
        + flux * psf(model, x - x0, y - y0)
        + 2200 * psf(model, x - xx - 3.1, y - yy + 1.6)
    )
    mask = np.zeros(image.shape, dtype=np.int64)
    mask[23, 23] = 1 << 11
    image[23, 23] = 1e10
    for inner in [1.5, 2.0, 2.5]:
        i = 0.04715
        args = (mask, model, xx, yy, [(3.1, -1.6)], inner, i)
        a = fit_cutout(image, *args)
        core = image.copy()
        core[np.hypot(x - xx, y - yy) < inner] = 1e14
        b = fit_cutout(core, *args)
        assert np.isclose(a["raw"], flux, rtol=1e-8)
        assert np.isclose(a["added"], flux * (1 + i), rtol=1e-8)
        assert np.isclose(a["neighbor_ratio"], 2200 / flux, rtol=1e-8)
        assert a["raw"] == b["raw"] and a["added"] == b["added"]
        assert a["sat_annulus"] == 1
    # A pure cosine at the frozen phase, with the repeated frame collapsed.
    f = pd.read_csv(ROOT / "frames.csv").query("run=='four'").copy()
    i = INJECT["four", 1]
    c = np.cos(2 * np.pi * (f.phase - PK["four"]))
    t = f.assign(
        band=1,
        designation=TARGET,
        method="primary",
        x=f.phase,
        y=c,
        mag=7.967,
        flux=200 + 200 * i * c,
        flux_added=200 + 400 * i * c,
        sat_core=0,
    )
    out = fit(scans(t))
    assert out["n"] == 13 and abs(out["cosine"] - i) < 1e-7
    assert abs(out["sine"]) < 1e-7 and abs(out["response"] - 1) < 1e-6
    print(
        "PASS synthetic PSF, blend, hot pixel, core exclusion, injected harmonic, shared scan"
    )


def results():
    p = pd.read_csv(ROOT / "photometry.csv")
    f = pd.read_csv(ROOT / "frames.csv")
    h = pd.read_csv(ROOT / "harmonics.csv")
    cal = pd.read_csv(ROOT / "calibration.csv")
    q = pd.read_csv(ROOT / "sensitivity.csv")
    target = p[(p.role == "target") & (p.method == "primary")]
    assert (
        p.ok.all()
        and p.n_cal.min() >= 15
        and p.pixels.min() >= 80
        and p.near_pixels.min() >= 10
    )
    assert len(cal) == 3 * 2 * 28
    assert not p.duplicated(
        ["scan_id", "frame_num", "band", "designation", "method"]
    ).any()
    assert len(target) == 56 and len(f) == 28
    assert (target.groupby("band").scan_id.nunique() == 27).all()
    assert np.max(np.hypot(target.shift_x, target.shift_y)) < 0.71
    for case in q.itertuples():
        r = h.loc[h.run.eq(case.run) & h.band.eq(case.band) & h.method.eq(case.method)]
        test = summary(r)
        for k in [
            "signed_mJy",
            "sine_mJy",
            "upper_mJy",
            "inj_median",
            "err_mJy",
            "nmatch",
            "nctrl",
        ]:
            assert np.isclose(test[k], getattr(case, k), rtol=1e-6, atol=5.0e-7), k
    assert not h.loc[h.designation.eq(TARGET), "usable"].eq(False).any()
    pred = pd.read_csv(ROOT / "forecast.csv").set_index("quantity")
    assert abs(pred.loc["forecast_W1_mJy", "measured"] - 9.36176) < 0.002
    print(
        "PASS all 56 target fits, frame cuts, scan counts, control statistics and power-law prediction"
    )


def pixel_audit():
    rows = pd.read_csv(ROOT / "downloads.csv")
    assert len(rows) == 114
    for r in rows.itertuples():
        with (SCRATCH / r.name).open("rb") as stream:
            assert hashlib.file_digest(stream, "sha256").hexdigest() == r.sha256, r.name
    t = pd.read_csv(ROOT / "target_frames.csv")
    f = field()
    close = f[(f.dist < 40) & (f.designation != TARGET)]
    for row in t.loc[t.method.eq("primary")].itertuples():
        data, mask, h = detector(row, row.band)
        model = local_model(grid(row.band), row.x, row.y, data.shape)
        pos = close[close[f"w{row.band}sigmpro"] > 0][["ra", "dec"]].to_numpy()
        delta = WCS(h).all_world2pix(pos, 0, quiet=True) - [row.x, row.y]
        near = delta[np.linalg.norm(delta, axis=1) <= 9]
        assert len(near) == row.n_other
        args = (mask, model, row.x, row.y, near, 2.0, row.inj)
        a = fit_cutout(data, *args)
        ix, iy = XX + round(row.x), YY + round(row.y)
        use = np.hypot(ix - row.x, iy - row.y) < 2
        data[iy[use], ix[use]] = 1e12
        b = fit_cutout(data, *args)
        assert a["raw"] == b["raw"] and a["added"] == b["added"]
        assert abs(a["raw"] / row.raw - 1) < 1e-6
        assert abs(a["added"] / row.added - 1) < 1e-6
    print(
        "PASS image hashes and invariance to replacing every excluded target core in 56 images"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pixels", action="store_true")
    p.add_argument("--synthetic-only", action="store_true")
    args = p.parse_args()
    synthetic()
    if not args.synthetic_only:
        results()
    if args.pixels:
        pixel_audit()
