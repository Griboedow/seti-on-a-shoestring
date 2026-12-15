"""Verify the frozen exposure IDs and measure positions in the public ZTF PSF catalogs."""
from time import sleep

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

from geometry import ROOT, CACHE, irsa


STORE = CACHE / "ztf"
COLS = "expid,field,ccdid,qid,filtercode,obsjd,exptime,filefracday"


def frozen():
    nodes = pd.read_csv(ROOT / "positions.csv").set_index("node")
    selected = nodes.loc[pd.read_csv(ROOT / "nominations.csv").node].copy()
    ids = ",".join(map(str, sorted(selected.expid)))
    images = irsa("images.tbl", COLS, f"expid in ({ids}) and infobits<33554432")
    dates = images.set_index(["expid", "field", "ccdid", "qid", "filtercode"]).filefracday
    selected["filefracday"] = dates.loc[list(selected[dates.index.names].itertuples(
        index=False, name=None))].to_numpy()
    return selected


def frame_url(row):
    day = str(int(row.filefracday))
    name = (f"ztf_{day}_{int(row.field):06d}_{row.filtercode}_c{int(row.ccdid):02d}"
            f"_o_q{int(row.qid)}_psfcat.fits")
    return f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{day[:4]}/{day[4:8]}/{day[8:]}/{name}"


def download(path, url, params=None):
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    for trial in range(3):
        sleep(3 + 10 * trial)
        try:
            response = requests.get(url, params=params, timeout=(15, 80))
            response.raise_for_status()
            if path.suffix == ".fits" and not response.content.startswith(b"SIMPLE"):
                raise ValueError(f"Bad FITS file: {path.name}")
            path.write_bytes(response.content)
            break
        except requests.RequestException as err:
            status = getattr(getattr(err, "response", None), "status_code", None)
            print("Transfer", path.name, trial, status, flush=True)
            if trial == 2 or status in (403, 429):
                raise


def frame(row, path):
    download(path, frame_url(row))
    with fits.open(path, memmap=False) as hd:
        h, d = hd[0].header, hd[1].data
        assert (h["EXPID"], h["FIELDID"], h["CCDID"], h["QID"], h["FILTERID"]) == (
            row.expid, row.field, row.ccdid, row.qid, {"zg": 1, "zr": 2}[row.filtercode])
        a = pd.DataFrame({k: d[k].astype(float)
                          for k in ("sourceid", "ra", "dec", "mag", "sigmag", "flags")})
        a["mag"] += h["MAGZP"]
    return a


def scene(row):
    a = frame(row, STORE / f"frame{row.name}.fits")
    dra = ((a.ra - row.RA + 180) % 360 - 180) * np.cos(np.radians(row.Dec))
    a["sep"] = np.hypot(dra, a.dec - row.Dec) * 3600
    return a[a.sep <= 183].sort_values("sep").reset_index(drop=True)


def objects(row):
    fid = {"zg": 1, "zr": 2}[row.filtercode]
    sql = ("SELECT oid,ra,dec,nobs,ngoodobs,medianmag FROM ztf_objects_dr24 "
           f"WHERE field={int(row.field)} AND ccdid={int(row.ccdid)} AND qid={int(row.qid)} "
           f"AND fid={fid} AND nobs>=21 AND CONTAINS(POINT('ICRS',ra,dec),"
           f"CIRCLE('ICRS',{row.RA},{row.Dec},0.05))=1")
    path = STORE / f"ids{row.name}.csv"
    download(path, "https://irsa.ipac.caltech.edu/TAP/sync",
             dict(QUERY=sql, LANG="ADQL", FORMAT="csv", REQUEST="doQuery"))
    return pd.read_csv(path).set_index("oid")


if __name__ == "__main__":
    for node, row in frozen().iterrows():
        a = scene(row)
        print(node, len(a), a.iloc[0][["sep", "flags"]].to_list(), flush=True)
    for node, row in frozen().iterrows():
        print(node, len(objects(row)), "reference objects", flush=True)
