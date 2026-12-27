"""One calibrated MAST sector cutout per target. Keep the three requested windows."""

import io
import sys
import time
import zipfile
from hashlib import sha256

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from frames import HERE, KEYS, gather

URL = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def product(r, folder, session, offline):
    dest = folder / "scratch" / f"s{r.sector}_{r.source_id}.zip"
    params = {
        "ra": f"{r.ra_now:.9f}",
        "dec": f"{r.dec_now:.9f}",
        "sector": r.sector,
        "x": 21,
        "y": 21,
        "units": "px",
    }
    url = requests.Request("GET", URL, params=params).prepare().url
    if not dest.exists():
        if offline:
            return None
        print(time.strftime("%T", time.gmtime()), r.source_id, r.sector, flush=True)
        ans = session.get(url, timeout=(30, 230))
        ans.raise_for_status()
        assert ans.content.startswith(b"PK")
        dest.write_bytes(ans.content)
        time.sleep(2)
    with zipfile.ZipFile(dest) as z:
        for name in z.namelist():
            if not name.lower().endswith(".fits"):
                continue
            with fits.open(io.BytesIO(z.read(name)), memmap=False) as h:
                head = h[0].header
                if (head["SECTOR"], head["CAMERA"], head["CCD"]) != (r.sector, r.camera, r.ccd):
                    continue
                a = h[1].data
                x, y = WCS(h[2].header).all_world2pix([[r.ra_now, r.dec_now]], 0)[0]
                assert max(abs(x - 10), abs(y - 10)) < 1.6
                t = a["TIME"].astype(float) - a["TIMECORR"].astype(float)
                ok = np.isfinite(t)
                assert np.all(np.diff(t[ok]) > 0) and len(t[ok]) > 12
                return {
                    "t": t,
                    "quality": a["QUALITY"].astype(int),
                    "x": x,
                    "y": y,
                    "url": url,
                    "flux": a["FLUX"].astype("f4"),
                    "err": a["FLUX_ERR"].astype("f4"),
                }
    raise ValueError(f"No matching CCD in {dest.name}")


def digest(a, j):
    b = sha256()
    for k in KEYS:
        b.update(np.asarray(a[k][j]).tobytes())
    return b.hexdigest()


def extract(m, t):
    ok = np.flatnonzero(np.isfinite(m["t"]))
    j = np.argmin(abs(m["t"][ok] - t))
    wanted = j + np.arange(-6, 7)
    bad = (wanted < 0) | (wanted >= len(ok))
    ii = ok[np.clip(wanted, 0, len(ok) - 1)]
    f, e = m["flux"][ii], m["err"][ii]
    tm, q = m["t"][ii], m["quality"][ii]
    f[bad] = np.nan
    e[bad] = np.nan
    tm[bad] = np.nan
    q[bad] = -1
    ii[bad] = -1
    a = {
        "flux": f,
        "err": e,
        "x": np.full(13, m["x"]),
        "y": np.full(13, m["y"]),
        "x0": np.zeros(13, int),
        "y0": np.zeros(13, int),
        "start": tm - 900 / 86400,
        "end": tm + 900 / 86400,
        "time": tm,
        "index": ii,
        "quality": q,
        "mask": ~np.isfinite(f) | ~np.isfinite(e) | (e <= 0),
        "url": np.full(13, m["url"]),
    }
    a["sha256"] = np.array([digest(a, i) for i in range(13)])
    return a


def prepare(folder, offline):
    cache = folder / "scratch" / "ffi"
    cache.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session:
        for r in pd.read_csv(folder / "ranked.csv").itertuples():
            m = product(r, folder, session, offline)
            if m is None:
                continue
            for shift in (0, -1, 1):
                dest = cache / f"{r.source_id}_{r.transit_id}_{shift}.npz"
                np.savez_compressed(dest, **extract(m, r.tdb + shift))
    gather(folder, offline=True)


if __name__ == "__main__":
    prepare(
        HERE.parent / "january"
        if "--january" in sys.argv
        else (HERE.parent / "gaia" if "--targeted" in sys.argv else HERE),
        offline="--offline" in sys.argv,
    )
