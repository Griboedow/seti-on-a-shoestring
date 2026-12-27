"""Difference photometry for 13-pixel TESS stamps across three cadence regimes."""

import hashlib
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
sys.path.insert(1, str(ROOT.parent / "repeat"))
from download import address
from series import correct


def file(r):
    if r.sector == 7:
        return ROOT.parent / "sky" / "scratch" / "s7_5480059965377428096.zip"
    return (
        ROOT.parent / "repeat" / "scratch" if r.sector <= 26 else SCR
    ) / f"{r.tic}_{r.sector}.zip"


def fetch(r, product=None):
    with zipfile.ZipFile(file(r) if product is None else product) as z:
        for name in z.namelist():
            if not name.lower().endswith(".fits"):
                continue
            raw = z.read(name)
            with fits.open(io.BytesIO(raw), memmap=False) as h:
                head = h[0].header
                if tuple(head[k] for k in ("SECTOR", "CAMERA", "CCD")) != (
                    r.sector,
                    r.camera,
                    r.ccd,
                ):
                    continue
                q = h[1].data
                wcs = WCS(h[2].header)
                xy = wcs.all_world2pix(
                    [
                        [r.ra, r.dec],
                        getattr(r, "companion", [99.25987316737215, -60.80615886464219]),
                    ],
                    0,
                )
                offset = (q["FLUX"].shape[1] - 13) // 2
                xy -= offset
                x, y = xy[0]
                assert max(abs(x - 6), abs(y - 6)) < 1.6
                t = q["TIME"].astype(float) - q["TIMECORR"].astype(float)
                cols = slice(offset, offset + 13)
                f = q["FLUX"][:, cols, cols].astype("f4")
                e = q["FLUX_ERR"][:, cols, cols].astype("f4")
                t = correct(t, r)
                ok = (q["QUALITY"] == 0) & np.isfinite(t)
                url = address(r)
                if r.sector == 7:
                    m = pd.read_csv(ROOT.parent / "sky" / "images.csv")
                    url = m[m.source_id == r.source_id].url.iloc[0]
                meta = {
                    "url": url,
                    "product": name,
                    "sha256": hashlib.sha256(raw).hexdigest(),
                    "sector": r.sector,
                    "x": x,
                    "y": y,
                    "other_x": xy[1, 0],
                    "other_y": xy[1, 1],
                    "records": len(t),
                }
                return t, f, e, ok, meta
    raise ValueError("Camera or CCD mismatch")


def reduce_sector(r, retain=False, product=None):
    t, f, e, ok, meta = fetch(r, product)
    v, u = np.indices((13, 13))
    x, y = u - meta["x"], v - meta["y"]
    radius = np.hypot(x, y)
    valid = np.isfinite(f + e) & (e > 0)
    sky = (radius > 3) & (radius <= 5.9)
    ok &= valid[:, radius <= 2].all(axis=1) & (valid[:, sky].sum(1) >= 46)
    j = np.flatnonzero(ok)
    f = f[j].astype(float)
    e = e[j].astype(float)
    f[~valid[j]] = np.nan
    assert np.all(np.diff(t[j]) > 0)
    ref = np.median(f, axis=0)
    data = f - ref
    # Fit the plane only to sky pixels valid throughout the reference.
    bg = sky & np.isfinite(ref)
    assert bg.sum() >= 42
    mat = np.stack([np.ones_like(x), x, y], axis=-1)
    for _ in range(2):
        coeff = data[:, bg] @ np.linalg.pinv(mat[bg]).T
        res = data - np.einsum("ijk,nk->nij", mat, coeff)
        scatter = np.median(abs(res[:, bg]), axis=0)
        bg[bg] = scatter <= 4 * max(np.median(scatter), 1e-10)
    d = pd.DataFrame(
        {
            "index": j,
            "sector": r.sector,
            "seconds": r.seconds,
            "bjd": t[j],
            "background": coeff[:, 0],
        }
    )
    for key, rad in [("large", 2), ("small", 1.5)]:
        ap = radius <= rad
        d[key] = np.sum(res[:, ap], axis=1)
        d[key + "_err"] = np.sqrt(
            (e[:, ap] ** 2).sum(1) + np.median(e[:, bg] ** 2, axis=1) * ap.sum() ** 2 / bg.sum()
        )
    meta.update(usable=len(d), sky=int(bg.sum()))
    return d, meta, res if retain else None


def extract(test):
    df = pd.read_csv(ROOT / "all.csv")
    parts = []
    records = []
    for r in df[df.test == test].itertuples():
        if not file(r).exists():
            raise FileNotFoundError(file(r))
        d, meta, _ = reduce_sector(r)
        parts.append(d)
        records.append(meta)
        print(r.sector, len(d), meta["sky"], flush=True)
    tag = "test" if test else "train"
    t = pd.concat(parts, ignore_index=True)
    t.to_csv(
        ROOT / (tag + ".csv.gz"),
        index=False,
        float_format="%.14g",
        compression={"method": "gzip", "mtime": 0},
    )
    pd.DataFrame(records).to_csv(ROOT / (tag + "_files.csv"), index=False)
    print(tag, len(t))


def clean(df):
    parts = []
    for _, g in df.groupby("sector"):
        v = g.copy()
        n = round(86400 / g.seconds.iloc[0])
        t = g.bjd.to_numpy()
        left = np.searchsorted(t, t - 0.5)
        right = np.searchsorted(t, t + 0.5)
        ok = (np.arange(len(t)) - left >= n * 0.22) & (right - np.arange(len(t)) >= n * 0.22)
        for k in ["large", "small", "background"]:
            s = g[k].to_numpy()
            med = (
                pd.Series(s, index=pd.to_timedelta(t, unit="D"))
                .rolling("24h", center=True)
                .median()
                .to_numpy()
            )
            lost = med - s
            scatter = 1.4826 * np.median(abs(lost - np.median(lost)))
            noise = np.maximum(g[k + "_err"].to_numpy() if k != "background" else 1.0e-6, scatter)
            v[k + "_loss"] = lost
            v[k + "_z"] = lost / noise
        parts.append(v[ok])
    return pd.concat(parts, ignore_index=True).sort_values("bjd").reset_index(drop=True)


if __name__ == "__main__":
    extract("--test" in sys.argv)
