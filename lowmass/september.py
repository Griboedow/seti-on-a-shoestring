"""Frozen central W3 measurement, nearby calibrators and off-source rank checks."""

import numpy as np
import pandas as pd
from astropy import log
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from atlas import FOLDER
from forecast import ROOT, SCR

log.setLevel("ERROR")
ZERO = 31674.0
F_TARGET = ZERO * 10 ** (-0.4 * 9.050)
F_NEIGHBOR = ZERO * 10 ** (-0.4 * 12.146)
NO_EXCESS = F_TARGET / 4.65 + F_NEIGHBOR
RAD = 18.0
MODES = ("gaussian_6.5", "gaussian_5.5", "gaussian_7.5", "aperture_6.5")


def positions():
    cat = Table.read(
        SCR / "field_allwise_p3as_psd.tbl", format="ascii.ipac"
    ).to_pandas()
    target = cat.loc[cat.designation == "J051533.66-175436.4"].iloc[0]
    fid = np.array([target.ra, target.dec])
    scale = np.array([np.cos(np.deg2rad(fid[1])), 1]) * 3600.0
    ctrl = cat.loc[
        (cat.w3snr > 12)
        & (cat.w3mpro < 10.5)
        & (cat.nb == 1)
        & (cat.ext_flg == 0)
        & (cat.cc_flags.str[2] == "0")
        & (cat.w3rchi2 < 1.5)
        & (cat.dist > 45)
        & (cat.dist <= 875)
    ]
    ctrl = ctrl.sort_values("designation")
    offsets = (cat.loc[cat.w3snr >= 5, ["ra", "dec"]].to_numpy() - fid) * scale
    x, y = np.meshgrid(np.arange(-17, 18) * 45.0, np.arange(-17, 18) * 45.0)
    points = np.column_stack([x.ravel(), y.ravel()])
    radius = np.linalg.norm(points, axis=1)
    blank = points[
        (radius > 45.0) & (radius <= 800.0) & (cKDTree(offsets).query(points)[0] > 20)
    ]
    names = [
        target.designation,
        *ctrl.designation,
        *[f"blank{i:04d}" for i in range(len(blank))],
    ]
    reference = np.r_[
        F_TARGET, ZERO * 10 ** (-0.4 * ctrl.w3mpro), np.full(len(blank), np.nan)
    ]
    sky = np.vstack([fid, ctrl[["ra", "dec"]].to_numpy(), fid + blank / scale])
    roles = ["target"] + ["calibrator"] * len(ctrl) + ["blank"] * len(blank)
    return pd.DataFrame(
        {
            "name": names,
            "role": roles,
            "ra": sky[:, 0],
            "dec": sky[:, 1],
            "catalog_mJy": reference,
        }
    )


def measure(a, cover, scale, c):
    x, y = c
    off = int(np.ceil(RAD / min(scale))) + 1
    xi, yi = np.rint(c).astype(int)
    dimy, dimx = a.shape
    if not (off <= xi < dimx - off and off <= yi < dimy - off):
        return {}
    ys, xs = np.mgrid[yi - off : yi + off + 1, xi - off : xi + off + 1]
    dx = (xs - x) * scale[0]
    dy = (ys - y) * scale[1]
    rad = np.hypot(dx, dy)
    region = (rad <= RAD) & np.isfinite(a[ys, xs]) & (cover[ys, xs] > 0)
    if region.sum() < 0.95 * (rad <= RAD).sum():
        return {}
    z = a[ys, xs][region].astype(float)
    cols = np.column_stack([np.ones(len(z)), dx[region], dy[region]])
    record = {"coverage": cover[yi, xi]}
    for name in MODES:
        f = float(name.split("_")[-1])
        if name.startswith("gaussian"):
            beam = np.exp(-4 * np.log(2) * (rad[region] / f) ** 2)
            coef = np.linalg.lstsq(np.column_stack([beam, cols]), z, rcond=1e-10)[0]
            record[name] = float(coef[0])
        else:
            annulus = rad[region] > 12.0
            sky = np.linalg.lstsq(cols[annulus], z[annulus], rcond=1e-10)[0]
            record[name] = float((z - cols @ sky)[rad[region] < f].sum())
    return record


def evaluate(phase):
    a, h = fits.getdata(FOLDER / f"phase{phase}_int.fits", header=True)
    cov, ch = fits.getdata(FOLDER / f"phase{phase}_cov.fits", header=True)
    assert a.shape == cov.shape
    w = WCS(h).celestial
    scale = np.linalg.norm(w.pixel_scale_matrix, axis=0) * 3600.0
    assert np.allclose(scale, 1.375, atol=0.01)
    p = positions()
    sky = p[["ra", "dec"]].to_numpy()
    points = w.all_world2pix(sky, 0)
    assert np.max(np.abs(points - WCS(ch).celestial.all_world2pix(sky, 0))) < 0.02
    measurements = pd.DataFrame([measure(a, cov, scale, c) for c in points])
    v = pd.concat([p, measurements], axis=1)
    assert np.isfinite(v.loc[0, "coverage"]) and v.loc[0, "coverage"] > 0
    v["used"] = v.coverage >= 0.5 * v.loc[0, "coverage"]
    refs = v.loc[(v.role == "calibrator") & v.used]
    blanks = v.loc[(v.role == "blank") & v.used]
    assert len(refs) >= 5 and len(blanks) >= 100
    v["phase"] = phase
    summary = []
    for mode in MODES:
        amplitudes = refs[mode].to_numpy()
        F = refs.catalog_mJy.to_numpy()
        scale = F @ amplitudes / (F @ F)
        assert scale > 0
        leave = (F @ amplitudes - F * amplitudes) / (F @ F - F * F)
        quiet = blanks[mode].to_numpy()
        bg = np.median(quiet)
        scatter = 1.4826 * np.median(np.abs(quiet - bg))
        signal = float(v.loc[0, mode] - bg)
        flux = signal / scale
        noise = scatter / scale
        alternatives = signal / leave
        blank = (quiet - bg) / scale
        lower = flux - NO_EXCESS
        n_exceed = int((blank >= lower).sum())
        upper_tail = n_exceed / len(blank)
        agree = bool(np.abs(flux - F_TARGET) <= 2 * noise)
        bootstrap = np.mean(
            ((blank + F_TARGET - NO_EXCESS) >= np.quantile(blank, 0.95))
            & (np.abs(blank) <= 2 * noise)
        )
        zps = scale / (10 ** (0.4 * float(h.get("MAGZP", np.nan))) / ZERO)
        summary.append(
            {
                "phase": phase,
                "mode": mode,
                "target_coverage": v.loc[0, "coverage"],
                "calibrators": len(refs),
                "blanks": len(blanks),
                "scale_DN_per_mJy": scale,
                "median_blank_DN": bg,
                "scatter_DN": scatter,
                "relative_gain_error": noise / np.sqrt(F @ F),
                "largest_weight": np.max(F**2) / (F @ F),
                "calibration_residual_mJy": np.std(amplitudes / scale - F),
                "skip_one_min_mJy": alternatives.min(),
                "skip_one_max_mJy": alternatives.max(),
                "target_mJy": flux,
                "blank_noise_mJy": noise,
                "blank_q05": np.quantile(blank, 0.05),
                "blank_q95": np.quantile(blank, 0.95),
                "no_excess_mJy": NO_EXCESS,
                "persistent_mJy": F_TARGET,
                "above_blank": flux / noise,
                "above_photosphere": lower / noise,
                "exceedances": n_exceed,
                "upper_fraction": upper_tail,
                "persistent_difference_noise": (flux - F_TARGET) / noise,
                "agrees_persistent": agree,
                "flagged": bool(upper_tail <= 0.05 and agree),
                "recovery_fraction": bootstrap,
                "profile_to_header_total": zps,
            }
        )
        v[mode + "_mJy"] = (v[mode] - bg) / scale
    return v, pd.DataFrame(summary)


def main():
    rows = []
    summary = []
    for phase in [4, 3]:
        v, s = evaluate(phase)
        rows.append(v)
        summary.append(s)
    v = pd.concat(rows)
    q = pd.concat(summary)
    for name, t in [
        ("wise_summary", q),
        ("wise_stars", v[v.role != "blank"]),
        ("wise_blanks", v[v.role == "blank"]),
    ]:
        if name == "wise_blanks":
            t = t[
                ["phase", "name", "ra", "dec", "coverage", "used", "gaussian_6.5_mJy"]
            ]
        t.to_csv(
            ROOT / (name + ".csv"),
            index=False,
            float_format="%.10g",
            lineterminator="\n",
        )
    print(
        q[
            [
                "phase",
                "mode",
                "target_mJy",
                "blank_noise_mJy",
                "above_photosphere",
                "upper_fraction",
                "flagged",
                "recovery_fraction",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
