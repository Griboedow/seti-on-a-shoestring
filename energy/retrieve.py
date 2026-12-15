"""Public Swift/XRT mission products and calibration files, cached locally."""
from pathlib import Path
import hashlib
import time
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
CACHE.mkdir(exist_ok=True)
HOST = "https://heasarc.gsfc.nasa.gov/FTP/"
CAL = HOST + "caldb/data/swift/xrt/cpf/"
BASE = HOST + "swift/data/obs/"
SETS = [
    ("00036027001", "2006_08", 2, "s0", "20010101v012"),
    ("00036027002", "2025_09", 3, "s6", "20210101v016"),
]
S = requests.Session()
S.mount("https://", HTTPAdapter(max_retries=Retry(
    total=3, backoff_factor=2, status_forcelist=[429, 500, 502, 503, 504])))


def obtain(url):
    f = CACHE / url.split("/")[-1]
    if not f.exists():
        r = S.get(url, timeout=100)
        r.raise_for_status()
        if not (r.content.startswith(b"SIMPLE") or r.content.startswith(b"\x1f\x8b")):
            raise ValueError(f"Unexpected data for {f.name}")
        f.write_bytes(r.content)
        time.sleep(.8)
    return f


def files(calonly=False):
    urls = [CAL+"psf/swxpsf20010101v006.fits", CAL+"vign/swxvign20010101v001.fits",
            CAL+"eef/swxeef20010101v001.fits"]
    for obs, month, win, sub, rmf in SETS:
        urls += [CAL+f"rmf/swxpc0to12{sub}_{rmf}.rmf", CAL+f"arf/swx{sub}_20010101v001.arf"]
        if not calonly:
            a = BASE+f"{month}/{obs}/xrt/"
            urls += [a+f"event/sw{obs}xpcw{win}po_cl.evt.gz",a+f"products/sw{obs}xpc_ex.img.gz"]
    info = []
    for url in urls:
        f = obtain(url)
        info.append(dict(file=f.name,bytes=f.stat().st_size,
                         sha256=hashlib.sha256(f.read_bytes()).hexdigest(),url=url))
        print(f.name, f.stat().st_size, flush=True)
    if not calonly:
        manifest = ROOT / "inputs.csv"
        fresh = pd.DataFrame(info)
        if manifest.exists():
            saved = pd.read_csv(manifest)
            if not saved.equals(fresh):
                raise ValueError("Swift inputs differ from the released manifest. Check the archive versions.")
        else:
            fresh.to_csv(manifest,index=False)


if __name__ == "__main__":
    files()
