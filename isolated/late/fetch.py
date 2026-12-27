"""One persistent MAST connection for the three prespecified TESS images."""

import io
import time
import zipfile
from pathlib import Path

import requests
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
RA, DEC = 99.267143100, -60.807170816
CASES = [(35, 89, 2), (39, 97, 4), (40, 98, 1)]
MAST = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def params(sector):
    return {
        "ra": f"{RA:.9f}",
        "dec": f"{DEC:.9f}",
        "sector": sector,
        "x": 13,
        "y": 13,
        "units": "px",
    }


def filename(sector):
    return SCR / f"375033106_{sector}.zip"


def run():
    SCR.mkdir(exist_ok=True)
    with requests.Session() as session:
        retry = Retry(total=2, backoff_factor=8, status_forcelist=(429, 500, 502, 503, 504))
        session.mount("https://", requests.adapters.HTTPAdapter(max_retries=retry))
        for attempt in range(5):
            todo = [s for _, s, _ in CASES if not filename(s).exists()]
            if not todo:
                return
            for sector in todo:
                print(time.strftime("%T", time.gmtime()), "request", sector, flush=True)
                try:
                    r = session.get(MAST, params=params(sector), timeout=(40, 220))
                    r.raise_for_status()
                    if not zipfile.is_zipfile(io.BytesIO(r.content)):
                        raise ValueError(r.text[:120])
                    q = filename(sector)
                    tmp = q.with_suffix(".part")
                    tmp.write_bytes(r.content)
                    tmp.replace(q)
                    print(
                        time.strftime("%T", time.gmtime()),
                        "saved",
                        sector,
                        len(r.content),
                        flush=True,
                    )
                    time.sleep(3)
                except (requests.RequestException, ValueError) as e:
                    print(
                        time.strftime("%T", time.gmtime()),
                        "failed",
                        sector,
                        str(e)[:135],
                        flush=True,
                    )
                    time.sleep(65)


if __name__ == "__main__":
    run()
