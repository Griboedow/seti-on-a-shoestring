"""Download only definitive ASM colour products for the fixed accreting sample."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from pathlib import Path
import time

import numpy as np
import requests
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
BASE = "https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/ASMProducts/definitive_1dwell/colors/"
NAMES = ("grs1915+105 cygx1 gx339-4 lmcx1 lmcx3 ss433 scox1 cygx2 cygx3 x1820-303 "
         "gx5-1 gx17+2 velax1 cenx3 herx1 lmcx4 gx301-2 cirx1").split()


def save(path, data):
    with path.open("w", newline="", encoding="utf-8") as file:
        wr = csv.DictWriter(file, fieldnames=list(data[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(data)


def extract(path):
    with fits.open(path, memmap=True) as hd:
        h = hd[1].header
        assert h["TELESCOP"] == "XTE" and h["INSTRUME"] == "ASM"
        assert h["TIMEUNIT"] == "d" and h["TIMEZERO"] == 0
        d = hd[1].data
        days = np.floor(d["TIME"]+h["MJDREFI"]+h["MJDREFF"]).astype(int)-50100
        band = np.char.strip(d["BAND"])
        keep = ((days >= 0) & (days < 5400) & np.isfinite(d["RATE"]) & np.isfinite(d["ERROR"])
                & (d["ERROR"] > 0) & (d["TIMEDEL"] >= 30) & (d["RDCHI_SQ"] >= 0)
                & (d["RDCHI_SQ"] <= 2))
        out = np.full((3, 5400), np.nan)
        assert set(band[keep]) == set("ABC")
        for i, b in enumerate("ABC"):
            m = keep & (band == b)
            day, values = days[m], d["RATE"][m].astype(float)
            order = np.lexsort((values, day))
            n = np.bincount(day, minlength=5400)
            k = n.cumsum()-n
            sel = n >= 2
            out[i, sel] = (values[order[k[sel]+n[sel]//2]]+
                           values[order[k[sel]+(n[sel]-1)//2]])/2
        out[:, ~np.isfinite(out).all(axis=0)] = np.nan
        return out.reshape(3, 3, 1800).transpose(1, 0, 2).copy(), len(d)


def acquire(star):
    url = BASE+"xa_"+star+"_d1.col"
    path = SCR / url.split("/")[-1]
    for trial in range(3):
        try:
            if not path.exists():
                r = requests.get(url, timeout=(15, 120))
                r.raise_for_status()
                assert r.status_code == 200 and r.content.startswith(b"SIMPLE") and len(r.content)%2880 == 0
                path.write_bytes(r.content)
            a, rows = extract(path)
            h = hashlib.sha256(path.read_bytes()).hexdigest()
            np.save(SCR / f"{star}.npy", a)
            print(star, rows, flush=True)
            return dict(star=star, url=url, rows=rows, size=path.stat().st_size, sha256=h,
                        reduced=hashlib.sha256(a.astype("<f8").tobytes()).hexdigest())
        except Exception as exc:
            print(star, type(exc).__name__, str(exc)[:120], flush=True)
            if trial == 2:
                raise
            time.sleep(2**trial)


if __name__ == "__main__":
    SCR.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        data = list(pool.map(acquire, NAMES))
    out = HERE / "manifest.csv"
    if out.exists():
        with out.open() as f:
            for row, original in zip(data, csv.DictReader(f), strict=True):
                assert all(str(row[k]) == v for k, v in original.items())
    else:
        save(out, data)
