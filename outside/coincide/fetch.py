"""Recreate the optical timing table from the two archived DR11 series."""
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"


def fetch(r):
    path = SCR / r.series
    if not path.exists():
        response = requests.get(r.url, timeout=60)
        response.raise_for_status()
        assert sha256(response.content).hexdigest() == r.sha256
        path.write_bytes(response.content)
    assert sha256(path.read_bytes()).hexdigest() == r.sha256
    t, mag, err, sec, trig, flags, corr = np.loadtxt(path, usecols=(0,1,2,3,15,16,18)).T
    good = (err > 0) & (err < .1) & (flags == 0) & (trig == 0) & (abs(mag) < 1) & (abs(corr) < 1)
    start, stop = Time(["2014-01-01", "2017-01-01"], scale="tdb").jd
    return pd.DataFrame(dict(tel=int(r.series[-1]), bjd=t, seconds=sec, good=good))[
        (t >= start) & (t < stop)]


if __name__ == "__main__":
    SCR.mkdir(exist_ok=True)
    s = pd.read_csv(ROOT / "../../redlight/manifest.csv")
    with ThreadPoolExecutor(2) as pool:
        data = pd.concat(pool.map(fetch, s[s.series != "early"].itertuples()))
    data.to_csv(ROOT / "mearth.csv.gz", index=False, float_format="%.6f", compression={"method": "gzip", "mtime": 0})
