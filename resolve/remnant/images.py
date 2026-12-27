"""Rebuild 7x7 target cutouts from IRSA single-exposure W2 intensities and masks."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
import gzip
import sys
import time
import warnings
import requests
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from select_frames import ROOT, PROJECT, check

sys.dont_write_bytecode = True
sys.path.insert(0,str(PROJECT / "wings"))
from shared import apparent

CACHE = ROOT / "scratch"
OLD = PROJECT / "resolve/visit/scratch"
BASE = "https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/"
MIRROR = "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/p1bm_frm/"
warnings.filterwarnings("ignore",category=FITSFixedWarning)


def download(item):
    filename, url = item
    path = (OLD if (OLD / filename).exists() else CACHE) / filename
    if not path.exists():
        for delay in [0,2,8,15]:
            time.sleep(delay)
            try:
                location = url if delay in (0,8) else url.replace(BASE,MIRROR)
                reply = requests.get(location,timeout=(15,75))
                reply.raise_for_status()
                raw = reply.content
                assert raw.startswith((b"SIMPLE",b"\x1f\x8b")) and len(raw)<8000000
                path.write_bytes(raw)
                break
            except (requests.RequestException,AssertionError) as err:
                if delay==15:
                    print("Missing",filename,str(err)[:110],flush=True)
                    return None
    content = path.read_bytes()
    return dict(name=filename,url=url,mirror=url.replace(BASE,MIRROR),size=len(content),sha256=sha256(content).hexdigest())


def names(r):
    s, f = r.scan_id, f"{r.frame_num:03d}"
    for suffix in ["int-1b.fits","msk-1b.fits.gz"]:
        name = f"{s}{f}-w2-{suffix}"
        yield name, f"{BASE}{s[-2:]}/{s}/{f}/{name}"


def cut(r,files):
    paths = []
    for name,url in names(r):
        if name not in files.index:
            return []
        paths.append((OLD if (OLD/name).exists() else CACHE)/name)
    data,h = fits.getdata(paths[0],header=True,memmap=False)
    m = fits.getdata(paths[1],memmap=False)
    assert h["SCAN"]==r.scan_id and h["FRNUM"]==r.frame_num and h["BAND"]==2
    assert abs(h["MJD_OBS"] - r.mjd)<1e-8 and data.shape==m.shape
    x,y = WCS(h).all_world2pix([apparent(r.mjd)],0)[0]
    assert 3<=x<data.shape[1]-4 and 3<=y<data.shape[0]-4
    rows = []
    for j in range(round(y)-3,round(y)+4):
        for i in range(round(x)-3,round(x)+4):
            rows.append((r.Index,i,j,x,y,int(m[j,i]),data[j,i]))
    return rows


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    f = pd.read_csv(ROOT / "frames.csv")
    check(f)
    requests_list = [entry for r in f.itertuples() for entry in names(r)]
    print("Files requested",len(requests_list))
    rows = []
    with ThreadPoolExecutor(6) as pool:
        for i,item in enumerate(as_completed([pool.submit(download,r) for r in requests_list]),1):
            result = item.result()
            if result is not None:
                rows.append(result)
            if i%50==0:
                print(i,"checked",len(rows),"available",flush=True)
    files = pd.DataFrame(rows).sort_values("name").reset_index(drop=True)
    assert files["size"].sum() < 3e9
    print(len(files),files["size"].sum())
    manifest = ROOT / "images.csv.gz"
    if manifest.exists():
        prior = pd.read_csv(manifest).set_index("name")
        assert set(prior.index).issubset(files.name)
        assert files.set_index("name").loc[prior.index,"sha256"].equals(prior.sha256)
    if not manifest.exists() or len(prior)<len(files):
        manifest.write_bytes(gzip.compress(files.to_csv(index=False).encode(),mtime=0))
    indexed = files.set_index("name")
    pixels = [v for r in f.itertuples() for v in cut(r,indexed)]
    cutouts = pd.DataFrame(pixels,columns="frame x y x0 y0 mask value".split())
    print(cutouts.frame.nunique(),"images extracted")
    (ROOT / "pixels.csv.gz").write_bytes(gzip.compress(
        cutouts.to_csv(index=False,float_format="%.11f").encode(),mtime=0))
