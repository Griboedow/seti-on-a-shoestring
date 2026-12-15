"""Optionally prefill the same FITS cache from NASA's public HEASARC S3 mirror."""
from concurrent.futures import ThreadPoolExecutor
import os

import requests

from archive_rxte import BASE, NAMES, SCR

MIRROR = BASE.replace("heasarc.gsfc.nasa.gov/FTP", "nasa-heasarc.s3.us-east-1.amazonaws.com")


def fetch(star):
    name = "xa_"+star+"_d1.col"
    path = SCR / name
    if path.exists():
        return
    url = MIRROR+name.replace("+", "%2B")
    try:
        r = requests.get(url, timeout=(12, 90))
        r.raise_for_status()
        assert r.status_code == 200 and r.content.startswith(b"SIMPLE") and len(r.content)%2880 == 0
        part = path.with_suffix(".part")
        part.write_bytes(r.content)
        if not path.exists():
            os.replace(part, path)
            print(star, len(r.content), flush=True)
    except Exception as exc:
        print(star, str(exc)[:160], flush=True)


if __name__ == "__main__":
    SCR.mkdir(exist_ok=True)
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(fetch, reversed(NAMES)))
