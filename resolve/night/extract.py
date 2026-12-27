"""Recreate the accepted 2015 MEarth series using the original DR11 archive hashes."""
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
CACHE = ROOT / "scratch"


def extract(row):
    # Reuse an existing local download if available, without writing to that folder.
    prior = PROJECT / "outside/coincide/scratch" / row.series
    file = prior if prior.exists() else CACHE / row.series
    if not file.exists():
        r = requests.get(row.url, timeout=60)
        r.raise_for_status()
        assert sha256(r.content).hexdigest() == row.sha256
        file.write_bytes(r.content)
    assert sha256(file.read_bytes()).hexdigest() == row.sha256
    cols = ("bjd mag err sec zero fwhm ellipticity airmass x y angle sky peak segment "
            "version trigger flags common corrected").split()
    d = pd.DataFrame(np.loadtxt(file), columns=cols)
    d["tel"] = int(row.series[-1])
    start, stop = Time(["2015-01-01", "2016-01-01"], scale="tdb").jd
    keep = ((d.bjd >= start) & (d.bjd < stop) & (d.err > 0) & (d.err < .1) &
            (d["flags"] == 0) & (d.trigger == 0) & (abs(d.mag) < 1) & (abs(d.corrected) < 1))
    return d.loc[keep, "tel bjd mag err zero fwhm airmass angle segment version common".split()]


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    records = pd.read_csv(PROJECT / "redlight/manifest.csv")
    data = pd.concat([extract(r) for r in records.itertuples() if r.series != "early"])
    print("2015 measurements", data.groupby("tel").size().to_dict())
    data.to_csv(ROOT / "optical.csv.gz", index=False, float_format="%.8f",
                compression={"method": "gzip", "mtime": 0})
