"""Retrospective W3 registration check using only the field calibrators for shifts."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from september import FOLDER, ROOT, measure, positions


def check(phase):
    raw, h = fits.getdata(FOLDER / f"phase{phase}_int.fits", header=True)
    cov = fits.getdata(FOLDER / f"phase{phase}_cov.fits")
    wc = WCS(h).celestial
    scale = np.linalg.norm(wc.pixel_scale_matrix, axis=0) * 3600.0
    z = pd.read_csv(ROOT / "wise_stars.csv")
    y = z[(z.phase == phase) & z.used & (z.role == "calibrator")].reset_index(drop=True)
    pts = wc.all_world2pix(y[["ra", "dec"]].to_numpy(), 0)
    flux = y.catalog_mJy.to_numpy()
    a = positions()
    pix = wc.all_world2pix(a[["ra", "dec"]].to_numpy(), 0)
    offsets = np.arange(-4, 4.125, 0.25)
    u, v = np.meshgrid(offsets, offsets)
    shifts = np.column_stack([u.ravel(), v.ravel()]) / scale
    profile = np.array(
        [[measure(raw, cov, scale, c + d)["gaussian_6.5"] for c in pts] for d in shifts]
    )
    answers = []
    for omit in [-1, *range(len(y))]:
        use = np.arange(len(y)) != omit
        gain = (profile[:, use] @ flux[use]) / (flux[use] @ flux[use])
        b = np.argmax(gain)
        shift = shifts[b]
        data = pd.DataFrame([measure(raw, cov, scale, c + shift) for c in pix])
        blank = data[
            (a.role == "blank") & (data.coverage >= 0.5 * data.coverage.iloc[0])
        ]["gaussian_6.5"]
        bg = blank.median()
        answers.append(
            {
                "phase": phase,
                "omitted": y.name[omit] if omit >= 0 else "none",
                "offset_x_arcsec": shift[0] * scale[0],
                "offset_y_arcsec": shift[1] * scale[1],
                "gain": gain[b],
                "target_mJy": (data["gaussian_6.5"].iloc[0] - bg) / gain[b],
                "noise_mJy": 1.4826 * (blank - bg).abs().median() / gain[b],
            }
        )
    return answers


if __name__ == "__main__":
    d = pd.DataFrame(check(3) + check(4))
    d.to_csv(
        ROOT / "wise_alignment.csv",
        index=False,
        float_format="%.9g",
        lineterminator="\n",
    )
    print(d[d.omitted == "none"].round(3).to_string(index=False))
    print(d.groupby("phase").target_mJy.agg(["min", "max"]))
