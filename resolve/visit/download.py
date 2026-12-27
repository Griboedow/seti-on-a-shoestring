"""Rebuild the eleven accepted scan IDs and cache the thirteen W2 exposures and masks."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import time
import pandas as pd
import requests
import numpy as np

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
CACHE = ROOT / "scratch"
BASE = "https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/"


def frames():
    scans = pd.read_csv(PROJECT / "five/remnant/scales.csv").query("visit == 5")
    target = pd.read_csv(PROJECT / "floor/target.csv")
    v = target.merge(scans, on="scan_id", validate="one_to_one").sort_values("mjd")
    f = pd.read_csv(PROJECT / "phase/neowise.csv").query("source=='LHS1817' and band==2")
    f = f[f.scan_id.isin(v.scan_id)].sort_values("mjd").reset_index(drop=True)
    assert len(v) == 11 and len(f) == 13
    np.testing.assert_allclose(f.groupby("scan_id").mjd.mean().loc[v.scan_id], v.mjd,
                               rtol=0, atol=1e-8)
    return f[["scan_id","frame_num","mjd"]], v.reset_index(drop=True)


def fetch(url):
    name = url.rsplit("/", 1)[-1]
    path = CACHE / name
    if not path.exists():
        for i in range(3):
            try:
                reply = requests.get(url, timeout=(20,90))
                reply.raise_for_status()
                assert reply.content.startswith((b"SIMPLE", b"\x1f\x8b"))
                path.write_bytes(reply.content)
                break
            except (AssertionError, requests.RequestException):
                if i == 2:
                    raise
                time.sleep(2**i)
    content = path.read_bytes()
    print(name,len(content),flush=True)
    return dict(name=name, bytes=len(content), sha256=sha256(content).hexdigest(), url=url)


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    urls = []
    for r in frames()[0].itertuples():
        s, n = r.scan_id, f"{r.frame_num:03d}"
        for suffix in ["int-1b.fits", "msk-1b.fits.gz"]:
            urls.append(f"{BASE}{s[-2:]}/{s}/{n}/{s}{n}-w2-{suffix}")
    with ThreadPoolExecutor(4) as pool:
        manifest = pd.DataFrame(pool.map(fetch, urls))
    path = ROOT / "images.csv"
    if path.exists():
        pd.testing.assert_frame_equal(pd.read_csv(path),manifest)
    else:
        manifest.to_csv(path, index=False)
