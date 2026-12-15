"""Post-result audit of separate XMM-Newton OM PPS exposure headers and tables."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import sys

import numpy as np
import pandas as pd

from source import GROUP, HERE, RAW, URL, read, table, pin

AUDIT = ["receipt.json", "audit.py", "headers.csv"]


def individual(item, fetch=False):
    from astropy.io import fits
    exp, data = item
    suffix = f"S{exp:03}"
    path = RAW.parent/f"P0761040101OM{suffix}TIMESR1001.FTZ"
    url = URL.rsplit("/", 1)[0]+"/"+path.name
    if fetch and not path.exists():
        import requests
        r = requests.get(url, timeout=(15, 50))
        r.raise_for_status()
        assert r.content[:2] == b"\x1f\x8b"
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(r.content)
    b = path.read_bytes()
    with fits.open(io.BytesIO(gzip.decompress(b))) as h:
        a, t = h[0].header, h["RATE"].data
        assert a["OBJECT"] == "MV Lyr" and a["EXP_ID"] == f"0761040101{exp:03}"
        assert a["FILTER"] == "UVW1" and a["DATAMODE"] == "FAST"
        assert h["RATE"].header["TIMEDEL"] == 10 and len(t) == data.shape[1]
        for j, field in enumerate(["RATE", "ERROR", "BACKV", "BACKE"], 1):
            np.testing.assert_array_equal(t[field].astype(float)*10, data[j])
        offset = data[0]-t["TIME"]
        assert np.ptp(offset) < 1e-5
        row = dict(exposure=suffix, samples=len(t), delta_s=offset[0],
                   MOD8FLAG=a["MOD8FLAG"], MOD8FACT=a["MOD8FACT"],
                   CCD_ms=a["FRAMTIME"], exposure_s=a["EXPOSURE"],
                   bytes=len(b), sha256=hashlib.sha256(b).hexdigest(), url=url)
        return row


def audit(fetch=False):
    exposures = [item for group in GROUP for item in read(group)]
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(lambda item: individual(item, fetch), exposures))
    table("headers", pd.DataFrame(rows), fetch)
    pin("audit_lock.json", AUDIT, fetch)


if __name__ == "__main__":
    audit(sys.argv[1:] == ["--fetch"])

