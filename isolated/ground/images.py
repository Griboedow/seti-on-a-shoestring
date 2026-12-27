"""Fetch only six off-phase and comparison ZTF images, one request at a time."""

import time
from hashlib import sha256

import pandas as pd
import requests
from acquire import ROOT, SCR, STARS

TIC = 256299188
OID = 1857215400002526
CENTER = 59450.32545
IRSA = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/"


def urls():
    ra, dec = STARS[TIC]
    d = pd.read_csv(ROOT / f"ztf_{TIC}.csv.gz")
    stream = d[(d.oid == OID) & (d.state == "used")]
    selected = stream.loc[(stream.mjd - CENTER).abs().nsmallest(6).index]
    for suffix in ["sciimg", "mskimg", "psfcat"]:
        for e in selected.sort_values("mjd").itertuples():
            t = str(e.filefracday)
            c, q = int(e.ccdid, 16), int(e.qid, 16)
            name = f"ztf_{t}_{e.field:06}_z{e.band}_c{c:02}_o_q{q}_{suffix}.fits"
            address = IRSA + f"{t[:4]}/{t[4:8]}/{t[8:]}/{name}"
            dest = SCR / f"{e.expid}_{suffix}.fits"
            cutout = "" if suffix == "psfcat" else f"?center={ra},{dec}&size=180arcsec&gzip=false"
            yield e.expid, suffix, dest, address + cutout


def download():
    records = []
    for expid, kind, path, url in urls():
        for trial in range(3):
            if path.exists():
                break
            try:
                time.sleep(2.0)
                r = requests.get(url, timeout=(20, 60))
                print(expid, kind, r.status_code, len(r.content), r.content[:50], flush=True)
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE")
                path.write_bytes(r.content)
            except (OSError, ValueError, AssertionError, RuntimeError) as exc:
                print(str(exc)[:155], flush=True)
                time.sleep([25, 60, 120][trial])
        sha = sha256(path.read_bytes()).hexdigest() if path.exists() else ""
        records.append({"expid": expid, "kind": kind, "url": url, "sha256": sha})
    pd.DataFrame(records).to_csv(ROOT / "pair_images.csv", index=False)


if __name__ == "__main__":
    download()
