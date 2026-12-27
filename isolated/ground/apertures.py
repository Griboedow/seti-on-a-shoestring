"""Reanalysis of the off-phase ZTF pair. Image flux is measured without a PSF model."""

from hashlib import sha256

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from images import ROOT, SCR, STARS, TIC

RA, DEC = STARS[TIC]


def radius(t, ra, dec):
    return 3600 * np.hypot((t["ra"] - ra) * np.cos(np.deg2rad(dec)), t["dec"] - dec)


def sources(cat, expid, zp, neighbors):
    # The catalog flags two fitted PSF positions in each anomalous core.
    # Record every fitted position within 4 arcsec. Use the first control
    # to choose five nearby image comparisons, before examining their fluxes.
    sep = radius(cat, RA, DEC)
    if not neighbors:
        ok = (sep > 20) & (cat["snr"] > 15) & (cat["flags"] == 0) & (cat["chi"] < 2.5)
        for i in np.argsort(sep[ok])[:5]:
            star = cat[ok][i]
            neighbors.append((star["ra"], star["dec"]))
    for number, (ra, dec) in enumerate([(RA, DEC)] + neighbors):
        r = radius(cat, ra, dec)
        for i in np.flatnonzero(r < (4 if number == 0 else 0.9)):
            d = cat[i]
            yield {
                "expid": expid,
                "control": number,
                "from_target": sep[i],
                "from_reference": r[i],
                "source_id": d["sourceid"],
                "x": d["xpos"],
                "y": d["ypos"],
                "ra": d["ra"],
                "dec": d["dec"],
                "flux": d["flux"],
                "corrected": float(d["flux"]) * 10 ** (0.4 * (26 - zp)),
                "chi": d["chi"],
                "sharp": d["sharp"],
                "flags": d["flags"],
                "snr": d["snr"],
            }


def extract():
    d = pd.read_csv(ROOT / f"ztf_{TIC}.csv.gz").set_index("expid")
    meta = pd.read_csv(ROOT / "pair_images.csv")
    masks, stamps, rows, psf, neighbors = [], [], [], [], []
    for s in meta.itertuples():
        path = SCR / f"{s.expid}_{s.kind}.fits"
        assert sha256(path.read_bytes()).hexdigest() == s.sha256
    for expid in meta.expid.unique():
        obs = d.loc[expid]
        data, hdr = fits.getdata(SCR / f"{expid}_sciimg.fits", header=True)
        mask, hm = fits.getdata(SCR / f"{expid}_mskimg.fits", header=True)
        assert hm.comments["BIT11"] == "CONTAINS PSF-EXTRACTED SOURCE POSITION"
        assert hm.comments["BIT01"] == "CONTAINS SEXTRACTOR DETECTION"
        assert data.shape == mask.shape
        u, v = WCS(hdr).world_to_pixel_values(RA, DEC)
        x, y = round(float(u)), round(float(v))
        yx = np.s_[y - 15 : y + 16, x - 15 : x + 16]
        image = data[yx].astype(float)
        flags = mask[yx].astype("int16")
        assert image.shape == (31, 31) and np.isfinite(image).all()
        stamps.append(image.astype("float32"))
        masks.append(flags)
        cy, cx = v - y + 15, u - x + 15
        dy, dx = np.mgrid[:31, :31]
        dx, dy = dx - cx, dy - cy
        r = np.hypot(dx, dy)
        sky = np.median(image[(r >= 9) & (r <= 14)])
        zp = hdr["MAGZP"]
        net = (image - sky) * 10 ** (0.4 * (26 - zp))
        wt = net * (r <= 4)
        psf.extend(sources(fits.getdata(SCR / f"{expid}_psfcat.fits"), expid, zp, neighbors))
        rows.append(
            {
                "expid": expid,
                "visit": "pair" if expid in (169632519, 169632567) else "control",
                "bjd": obs.bjd,
                "psf_ratio": 1 - obs.loss,
                "zp": zp,
                "seeing": hdr["SEEING"],
                "infobits": hdr["INFOBITS"],
                "x": cx,
                "y": cy,
                "sky": sky,
                "f3": net[r <= 3].sum(),
                "f6": net[r <= 6].sum(),
                "dx": (dx * wt).sum() / wt.sum(),
                "dy": (dy * wt).sum() / wt.sum(),
                "bit11": ((flags[r <= 4] & 2048) > 0).sum(),
                "other_bits": ((flags[r <= 4] & ~2050) != 0).sum(),
            }
        )
    result = pd.DataFrame(rows)
    controls = result[result.visit == "control"]
    for col in ["f3", "f6"]:
        result[col + "_ratio"] = result[col] / controls[col].median()
    result["shift"] = np.hypot(result.dx - controls.dx.median(), result.dy - controls.dy.median())
    result.to_csv(ROOT / "pair.csv", index=False)
    cat = pd.DataFrame(psf)
    cat.to_csv(ROOT / "pair_psf.csv", index=False)
    np.savez_compressed(
        ROOT / "pair.npz", expid=result.expid.to_numpy(), images=stamps, masks=masks
    )
    print(
        result[
            ["expid", "visit", "psf_ratio", "f3_ratio", "f6_ratio", "shift", "bit11", "other_bits"]
        ].round(4)
    )
    pivot = cat.pivot_table(index="expid", columns="control", values="corrected", aggfunc="sum")
    print((pivot / pivot.loc[controls.expid].median()).round(3))


if __name__ == "__main__":
    extract()
