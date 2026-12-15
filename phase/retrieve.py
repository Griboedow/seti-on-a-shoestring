"""Archive retrieval for the LHS 1817 phase study, with a local-only raw cache."""

import hashlib
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / "scratch"
SCRATCH.mkdir(exist_ok=True)
TIC = 71038757
BASE = "https://stpubdata.s3.amazonaws.com/"
IRSA = "https://irsa.ipac.caltech.edu/TAP/sync"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SESSION = requests.Session()
SESSION.mount(
    "https://",
    HTTPAdapter(
        max_retries=Retry(
            total=3, backoff_factor=2, status_forcelist=[429, 500, 502, 503, 504]
        )
    ),
)
NAMES = ("LHS1817", "ref1", "ref2", "ref3", "ref4", "ref5")
COORDS = [
    (91.37424, 60.82061),
    (91.2052214, 60.8388009),
    (91.5327947, 60.7694364),
    (91.319646, 60.736061),
    (91.385760, 60.674017),
    (91.510264, 60.958891),
]
NEO = "neowiser_p1bs_psd"
CRYO = ("allsky_4band_p1bs_psd", "allsky_3band_p1bs_psd")
SECTORS = (19, 20, 59, 60, 73)


def fetch(path, url, params=None):
    f = SCRATCH / path
    query = requests.Request("GET", url, params=params).prepare().url
    if not f.exists():
        r = SESSION.get(query, timeout=180)
        r.raise_for_status()
        if path.endswith(".csv") and not r.content.startswith(b"ra,"):
            raise RuntimeError(f"Unexpected IRSA response for {path}")
        f.write_bytes(r.content)
        time.sleep(0.8)
    raw = f.read_bytes()
    return {
        "name": path,
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "url": query,
    }


def wise_query(table, idx=None):
    cols = [
        "ra",
        "dec",
        "mjd",
        "scan_id",
        "frame_num",
        "cc_flags",
        "ph_qual",
        "qual_frame",
        "moon_masked",
        "sso_flg",
    ]
    attrs = ("mpro", "sigmpro", "snr", "rchi2")
    if table == NEO:
        bands = [1, 2]
        u, v = COORDS[idx]
        radius = (20 if idx == 0 else 3) / 3600
        cond = f"CONTAINS(POINT(ra,dec),CIRCLE({u},{v},{radius:.10f}))=1"
        name = f"{table}_{idx}.csv"
    else:
        bands = range(1, 5 if table == CRYO[0] else 4)
        attrs += (
            "flux",
            "sigflux",
            "sat",
            "x",
            "y",
            "mag_1",
            "sigm_1",
            "flg_1",
            "mag_2",
            "sigm_2",
            "flg_2",
        )
        cond = (
            "CONTAINS(POINT(ra,dec),CIRCLE(91.37424,60.82061,0.180))=1 AND w2mpro<10.2"
        )
        name = f"{table}_field.csv"
    cols.extend(f"w{b}{v}" for b in bands for v in attrs)
    query = f"SELECT {','.join(cols)} FROM {table} WHERE " + cond
    return fetch(
        name,
        IRSA,
        {"QUERY": query, "LANG": "ADQL", "FORMAT": "csv", "REQUEST": "doQuery"},
    )


def gather():
    manifest = [
        fetch(
            "tic.tsv",
            VIZ,
            {
                "-source": "IV/39/tic82",
                "-c": "91.3751525 +60.8194011",
                "-c.rs": 100,
                "-out": "TIC,RAJ2000,DEJ2000,pmRA,pmDE,Tmag,GAIA",
                "-out.max": 100,
            },
        ),
        fetch(
            "sectors.json",
            "https://mast.stsci.edu/tesscut/api/v0.1/sector",
            {"ra": 91.37515, "dec": 60.8194},
        ),
    ]
    tic = f"{TIC:016d}"
    sub = "/".join(tic[j : j + 4] for j in range(0, 16, 4))
    for sector in SECTORS:
        f = f"S{sector}.xml"
        manifest.append(
            fetch(
                f,
                BASE,
                {"list-type": 2, "prefix": f"tess/public/tid/s{sector:04d}/{sub}/"},
            )
        )
        tree = ET.fromstring((SCRATCH / f).read_bytes())
        for x in tree.findall(".//{*}Key"):
            if x.text.endswith("-s_lc.fits"):
                manifest.append(fetch(x.text.split("/")[-1], BASE + x.text))
    for table in CRYO:
        manifest.append(wise_query(table))
    for idx in range(3):
        manifest.append(wise_query(NEO, idx))
    pd.DataFrame(manifest).to_csv(ROOT / "archive.csv", index=False)
    print(len(manifest), "public sources")


if __name__ == "__main__":
    gather()
