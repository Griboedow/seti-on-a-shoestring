"""Public MAST cutouts. Do not unpack reserved products until the periods are fixed."""

import sys
import time
from pathlib import Path

import pandas as pd
import requests
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
URL = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def path(r):
    return SCR / f"{r.tic}_{r.sector}.zip"


def address(r):
    params = {
        "ra": f"{r.ra:.9f}",
        "dec": f"{r.dec:.9f}",
        "sector": r.sector,
        "x": 13,
        "y": 13,
        "units": "px",
    }
    return requests.Request("GET", URL, params=params).prepare().url


def run(both):
    d = pd.read_csv(ROOT / "sectors.csv")
    if not both:
        d = d[~d.test]
    with requests.Session() as s:
        retry = Retry(total=4, backoff_factor=1.5, status_forcelist=(429, 500, 502, 503, 504))
        s.mount("https://", requests.adapters.HTTPAdapter(max_retries=retry))
        for attempt in range(6):
            failures = 0
            pending = [r for r in d.itertuples() if not path(r).exists()]
            if not pending:
                break
            for r in pending:
                stamp = time.strftime("%T", time.gmtime())
                try:
                    a = s.get(address(r), timeout=(40, 180))
                    a.raise_for_status()
                    if not a.content.startswith(b"PK"):
                        raise ValueError(f"not a zip, {len(a.content)} bytes")
                    tmp = path(r).with_suffix(".part")
                    tmp.write_bytes(a.content)
                    tmp.replace(path(r))
                    print(
                        stamp,
                        r.tic,
                        r.sector,
                        "test" if r.test else "train",
                        len(a.content),
                        flush=True,
                    )
                    failures = 0
                    time.sleep(2.5)
                except (requests.RequestException, ValueError) as e:
                    print(stamp, r.tic, r.sector, str(e)[:75], flush=True)
                    failures += 1
                    time.sleep(min(36, 8 * failures))
            if failures:
                time.sleep(30)


if __name__ == "__main__":
    run("--all" in sys.argv)
