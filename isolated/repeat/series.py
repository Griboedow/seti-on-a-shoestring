"""Fixed-aperture TESS photometry, keeping the final three sectors separate."""

import hashlib
import io
import sys
import zipfile

import numpy as np
import pandas as pd
from astropy.constants import c
from astropy.io import fits
from astropy.wcs import WCS
from download import ROOT, address, path
from scipy.interpolate import CubicHermiteSpline


def correct(obs, r):
    a, d = np.radians([r.ra, r.dec])
    vec = np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    with np.load(ROOT.parents[1] / "footprints" / "trajectory.npz") as f:
        z = f["state"]
    fit = CubicHermiteSpline(z[:, 0], z[:, 1:4], z[:, 4:7], axis=0, extrapolate=False)
    return obs + fit(obs) @ vec / c.to_value("au/d")


def read(r):
    with zipfile.ZipFile(path(r)) as z:
        for name in z.namelist():
            if not name.lower().endswith(".fits"):
                continue
            with fits.open(io.BytesIO(z.read(name)), memmap=False) as h:
                head = h[0].header
                if tuple(head[k] for k in ("SECTOR", "CAMERA", "CCD")) != (
                    r.sector,
                    r.camera,
                    r.ccd,
                ):
                    continue
                q = h[1].data
                x, y = WCS(h[2].header).all_world2pix([[r.ra, r.dec]], 0)[0]
                assert max(abs(x - 6), abs(y - 6)) < 1.6
                t = q["TIME"].astype(float) - q["TIMECORR"].astype(float)
                ok = (q["QUALITY"] == 0) & np.isfinite(t)
                err = q["FLUX_ERR"].astype(float)
                f = q["FLUX"].astype(float)
                okpix = np.isfinite(f + err) & (err > 0)
                v, u = np.indices((13, 13))
                rad = np.hypot(u - x, v - y)
                sky = (rad > 3) & (rad <= 5.8)
                ok &= okpix[:, rad <= 2].all(axis=1) & (okpix[:, sky].sum(1) >= 40)
                j = np.flatnonzero(ok)
                bjd = correct(t[j], r)
                d = pd.DataFrame({"index": j, "sector": r.sector, "tic": r.tic, "bjd": bjd})
                assert np.all(np.diff(bjd) > 0)
                background = np.nanmedian(np.where(okpix[j][:, sky], f[j][:, sky], np.nan), axis=1)
                d["background"] = background
                d["sky_sigma"] = np.nanmedian(
                    np.where(okpix[j][:, sky], err[j][:, sky], np.nan), axis=1
                )
                for key, radius in [("large", 2), ("small", 1.5)]:
                    a = rad <= radius
                    d[key] = np.sum(f[j][:, a], axis=1) - a.sum() * background
                    d[key + "_error"] = np.sqrt(
                        np.sum(err[j][:, a] ** 2, axis=1)
                        + a.sum() ** 2 * np.pi / 2 * d.sky_sigma**2 / sky.sum()
                    )
                meta = {
                    "tic": r.tic,
                    "sector": r.sector,
                    "rows": len(q),
                    "usable": len(d),
                    "camera": r.camera,
                    "ccd": r.ccd,
                    "x": x,
                    "y": y,
                    "url": address(r),
                    "product": name,
                    "sha256": hashlib.sha256(z.read(name)).hexdigest(),
                }
                return d, meta
    raise ValueError(f"No chip match for {r.tic} {r.sector}")


def extract(test=False):
    a = pd.read_csv(ROOT / "sectors.csv")
    a = a[a.test == test]
    parts = []
    log = []
    for r in a.itertuples():
        if not path(r).exists():
            print("missing", r.tic, r.sector, flush=True)
            continue
        d, meta = read(r)
        parts.append(d)
        log.append(meta)
    if not log:
        return
    nm = "test" if test else "train"
    t = pd.concat(parts, ignore_index=True).sort_values(["tic", "bjd"])
    print(t.groupby("tic").agg({"sector": "nunique", "bjd": ["min", "max", "count"]}))
    t.to_csv(
        ROOT / (nm + ".csv.gz"),
        index=False,
        float_format="%.14g",
        compression={"method": "gzip", "mtime": 0},
    )
    pd.DataFrame(log).to_csv(ROOT / (nm + "_files.csv"), index=False)
    return t


def standardize(raw):
    parts = []
    for _, g in raw.groupby(["tic", "sector"]):
        d = g.sort_values("bjd").reset_index(drop=True)
        for k in ["large", "small", "background"]:
            base = d[k].rolling(49, center=True, min_periods=18).median()
            good = (d.bjd - d.bjd.shift(12) < 0.31) & (d.bjd.shift(-12) - d.bjd < 0.31)
            loss = (base - d[k]).where(good)
            err = d[k + "_error"] if k != "background" else d.sky_sigma
            scale = max(1.4826 * np.nanmedian(np.abs(loss - np.nanmedian(loss))), np.nanmedian(err))
            d[k + "_z"] = loss / np.maximum(err, scale)
            d[k + "_loss"] = loss
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    return d.dropna().sort_values(["tic", "bjd"]).reset_index(drop=True)


if __name__ == "__main__":
    extract("--test" in sys.argv)
