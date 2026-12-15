"""Archive retrieval for the separate WISE three-band visit."""

import gzip
import hashlib
import io
import json
import re
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.table import Table

from forecast import DEC, POS, RA, ROOT, SCR

IRSA = "https://irsa.ipac.caltech.edu/"
PRE = {3: "cryo_3band/3band_p3am_cdd", 4: "allsky/4band_p3am_cdd"}
FOLDER = SCR / "atlas"
FOLDER.mkdir(exist_ok=True)
CREATED = 0.0
LOG = []


def get(name, link, params):
    global CREATED
    p = FOLDER / name
    if not p.exists():
        time.sleep(max(0.0, 25.5 - (time.monotonic() - CREATED)))
        CREATED = time.monotonic()
        with requests.get(link, params=params, timeout=(15, 120), stream=True) as resp:
            resp.raise_for_status()
            raw = resp.raw.read(18_000_000, decode_content=True)
            assert len(raw) < 18_000_000 and not raw.lstrip().startswith(b"<")
            url = resp.url
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        if name.endswith(".fits"):
            image = fits.getdata(io.BytesIO(raw))
            assert image.ndim == 2 and max(image.shape) <= 1400
        meta = {
            "file": name,
            "url": url,
            "sha256": hashlib.sha256(raw).hexdigest(),
            "bytes": len(raw),
        }
        p.with_suffix(".json").write_text(json.dumps(meta))
        p.with_suffix(".tmp").write_bytes(raw)
        p.with_suffix(".tmp").replace(p)
        print(name, len(raw), flush=True)
    LOG.append(json.loads(p.with_suffix(".json").read_text()))
    return p


def frames(phase):
    q = f"SELECT DISTINCT mjd,scan_id,frame_num,qual_frame,moon_masked FROM allsky_{phase}band_p1bs_psd WHERE CONTAINS(POINT(ra,dec),CIRCLE({RA},{DEC},0.0025))=1"
    p = get(
        f"phase{phase}.csv",
        IRSA + "TAP/sync",
        {"QUERY": q, "LANG": "ADQL", "FORMAT": "csv", "REQUEST": "doQuery"},
    )
    v = pd.read_csv(p, dtype={"moon_masked": str, "scan_id": str})
    v["phase"] = phase
    return v


def atlas(phase):
    p = get(f"tiles{phase}.tbl", IRSA + "ibe/search/wise/" + PRE[phase], {"POS": POS})
    q = Table.read(p, format="ascii.ipac").to_pandas()
    q = q.loc[q.band == 3].copy()
    if "ra" not in q.columns:
        q = q.rename(columns={"crval1": "ra", "crval2": "dec"})
    print(q[["coadd_id", "ra", "dec"]].to_string(index=False), flush=True)
    q["distance"] = np.hypot((q.ra - RA) * np.cos(np.deg2rad(DEC)), q.dec - DEC)
    name = q.sort_values(["distance", "coadd_id"]).iloc[0].coadd_id
    assert re.fullmatch(r"[0-9]{4}[mp][0-9]{3}_ab[34][0-9]", name)
    root = (
        IRSA
        + "ibe/data/wise/"
        + PRE[phase]
        + f"/{name[:2]}/{name[:4]}/{name}/{name}-w3-"
    )
    for mode, suffix in [("int", "int-3.fits"), ("cov", "cov-3.fits.gz")]:
        get(
            f"phase{phase}_{mode}.fits",
            root + suffix,
            {"center": POS, "size": "1360pix"},
        )


def main():
    if "--after-spectra" in sys.argv:
        while not (ROOT / "manifest.csv").exists():
            time.sleep(60)
        time.sleep(28)
    history = []
    for phase in [3, 4]:
        history.append(frames(phase))
        atlas(phase)
    all_visits = pd.concat(history).sort_values("mjd")
    all_visits.to_csv(ROOT / "wise_visits.csv", index=False)
    pd.DataFrame(LOG).to_csv(ROOT / "wise_inputs.csv", index=False)


if __name__ == "__main__":
    main()
