"""Read small excerpts around selected Kepler clocks from MAST long-cadence FITS."""

import hashlib
import io
import time
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from sources import ROOT, tables

ARCHIVE = "https://stpubdata.s3.amazonaws.com/"
CACHE = ROOT / "scratch" / "photometry"
CACHE.mkdir(exist_ok=True, parents=True)
CHOICES = (1557.01, 2675.01, 1546.01, 3246.01, 1074.01)
SESSION = requests.Session()
SESSION.mount(
    "https://",
    HTTPAdapter(
        max_retries=Retry(
            total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504]
        )
    ),
)


def fetch(url, name, params=None):
    dest = CACHE / name
    if not dest.exists():
        r = SESSION.get(url, params=params, timeout=60)
        r.raise_for_status()
        dest.write_bytes(r.content)
        time.sleep(0.35)
    return dest.read_bytes()


def files(kic):
    name = f"{kic:09d}"
    prefix = "kepler/public/lightcurves/" + name[:4] + "/" + name + "/"
    tree = ET.fromstring(
        fetch(ARCHIVE, name + ".xml", {"list-type": 2, "prefix": prefix})
    )
    assert tree.find("{*}IsTruncated").text == "false"
    return [
        ARCHIVE + e.text
        for e in tree.findall(".//{*}Key")
        if e.text.endswith("_llc.fits")
    ]


def main():
    e, m = tables()
    all_files = []
    snippets = []
    rejected = []
    for k in CHOICES:
        kic = int(m.at[k, "KIC"])
        urls = files(kic)
        print(k, kic, len(urls), flush=True)
        ts = e[e.KOI == k].sort_values("tn")
        tn = ts.tn.to_numpy()
        dur = m.at[k, "Dur"] / 24
        for url in urls:
            blob = fetch(url, url.split("/")[-1])
            with fits.open(io.BytesIO(blob), memmap=False) as ff:
                assert ff[0].header["KEPLERID"] == kic
                q = ff[0].header["QUARTER"]
                a = ff[1].data
                t = (
                    a["TIME"].astype(float)
                    + ff[1].header["BJDREFI"]
                    + ff[1].header.get("BJDREFF", 0)
                    - 2454900.0
                )
                good = (
                    (a["SAP_QUALITY"] == 0)
                    & np.isfinite(t)
                    & np.isfinite(a["SAP_FLUX"])
                    & np.isfinite(a["PDCSAP_FLUX"])
                )
                nxt = np.searchsorted(tn, t).clip(1, len(tn) - 1)
                j = np.where(
                    np.abs(t - tn[nxt]) < np.abs(t - tn[nxt - 1]), nxt, nxt - 1
                )
                window = np.abs(t - tn[j]) < 2.1 * dur
                keep = good & window
                if k == 2675.01:
                    issue = (
                        window
                        & ~good
                        & np.isfinite(a["SAP_FLUX"])
                        & np.isfinite(a["PDCSAP_FLUX"])
                    )
                    rejected.append(
                        pd.DataFrame(
                            {
                                "KOI": k,
                                "quarter": q,
                                "N": ts.N.to_numpy()[j[issue]],
                                "offset": (t[issue] - tn[j[issue]]) * 1440,
                                "sap": a["SAP_FLUX"][issue].astype(float),
                                "pdc": a["PDCSAP_FLUX"][issue].astype(float),
                                "cadence": a["CADENCENO"][issue].astype(int),
                                "quality": a["SAP_QUALITY"][issue].astype(int),
                            }
                        )
                    )
                snippets.append(
                    pd.DataFrame(
                        {
                            "KOI": k,
                            "quarter": q,
                            "N": ts.N.to_numpy()[j[keep]],
                            "offset": (t[keep] - tn[j[keep]]) * 1440,
                            "sap": a["SAP_FLUX"][keep].astype(float),
                            "pdc": a["PDCSAP_FLUX"][keep].astype(float),
                            "cadence": a["CADENCENO"][keep].astype(int),
                        }
                    )
                )
            all_files.append(
                {
                    "KOI": k,
                    "KIC": kic,
                    "quarter": q,
                    "url": url,
                    "sha256": hashlib.sha256(blob).hexdigest(),
                    "bytes": len(blob),
                    "good": int(good.sum()),
                    "retained": int(keep.sum()),
                }
            )
        print(k, "complete", flush=True)
    pd.concat(rejected).to_csv(ROOT / "quality.csv", index=False, float_format="%.10g")
    pd.DataFrame(all_files).to_csv(ROOT / "lightcurves.csv", index=False)
    pd.concat(snippets).sort_values(["KOI", "N", "offset"]).to_csv(
        ROOT / "snippets.csv.gz",
        index=False,
        float_format="%.10g",
        compression={"method": "gzip", "mtime": 0},
    )


if __name__ == "__main__":
    main()
