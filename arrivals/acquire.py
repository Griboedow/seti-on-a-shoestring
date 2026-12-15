"""Serial, resumable downloads of the nominated SPOC two-minute products."""
import hashlib
import time

from astropy.io import fits
import pandas as pd
import requests

from geometry import CACHE, ROOT


FILES = CACHE / "tess"


def catalog():
    df = pd.read_csv(ROOT / "positions.csv").drop_duplicates(["sector", "TICID"])
    for row in df.itertuples():
        s, tic = row.sector, f"{row.TICID:016d}"
        prefix = {56: "2022244194134", 57: "2022273165103"}[s]
        suffix = {56: "0243", 57: "0245"}[s]
        name = f"tess{prefix}-s{s:04d}-{tic}-{suffix}-s_lc.fits"
        folder = "/".join(tic[i:i+4] for i in range(0, 16, 4))
        url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04d}/{folder}/{name}"
        yield row, FILES / name, url


def verify(path, row):
    with fits.open(path, memmap=False) as hd:
        h, t = hd[0].header, hd[1].header
        assert (h["TICID"], h["SECTOR"], h["CAMERA"], h["CCD"]) == (
            row.TICID, row.sector, row.Camera, row.CCD)
        assert abs(t["TIMEDEL"] * 86400 - 120) < .1 and t["BJDREFI"] == 2457000
        assert t["BJDREFF"] == 0 and t["TIMESYS"] == "TDB"
        assert len(hd[1].data) == t["NAXIS2"]
    return hashlib.sha256(path.read_bytes()).hexdigest()


def acquire():
    FILES.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    files = list(catalog())
    inventory = []
    for i, (row, path, url) in enumerate(files):
        if not path.exists():
            tmp = path.with_suffix(".part")
            for attempt in range(4):
                source = url if attempt < 2 else (
                    "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/" + path.name)
                try:
                    response = session.get(source, timeout=(15, 75))
                    response.raise_for_status()
                    tmp.write_bytes(response.content)
                    verify(tmp, row)
                    tmp.replace(path)
                    break
                except (requests.RequestException, OSError, AssertionError) as err:
                    status = getattr(getattr(err, "response", None), "status_code", None)
                    print(path.name, type(err).__name__, status, flush=True)
                    if attempt < 3:
                        time.sleep(120 if status in {403, 429} else 5 * (attempt + 1))
            time.sleep(1.2)
        sha = verify(path, row) if path.exists() else ""
        inventory.append((path.name, sha))
        if (i + 1) % 20 == 0 or i + 1 == len(files):
            print(f"{i+1}/{len(files)}, missing {sum(not r[1] for r in inventory)}", flush=True)
    pd.DataFrame(inventory, columns=["product", "sha256"]).to_csv(CACHE / "inventory.csv", index=False)
    if any(not digest for _, digest in inventory):
        raise RuntimeError("Incomplete download. Run again to resume.")


if __name__ == "__main__":
    acquire()
