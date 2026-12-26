"""Obtain the TESS response, Gaia XP and selected PHOENIX spectra from tidal-study manifests."""
import hashlib
import io
from pathlib import Path
import sys
import time
import zipfile

from astropy.io.votable import parse_single_table
import numpy as np
import pandas as pd
import requests

ROOT=Path(__file__).resolve().parent
CACHE=ROOT/"scratch"
INPUT=ROOT.parents[1]/"tides"


def read_xp(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        record=z.namelist()[0]
        assert "1005873614080407296" in record
        table=parse_single_table(io.BytesIO(z.read(record))).to_table()
    w,f=np.array(table["wavelength"],float),np.array(table["flux"],float)
    assert w[0]==336 and w[-1]==1020 and np.all(np.diff(w)==2) and np.all(np.isfinite(f))
    digest=hashlib.sha256(np.stack((w,f)).astype("<f8").tobytes()).hexdigest()
    assert digest=="f99fd4a80a13f379fa15ff3fb17f30b3589551eccbf2d1bd2fa69039e0bcc636"
    print("Gaia XP arrays",digest,flush=True)
    return w,f


def get(names):
    manifest=pd.concat([pd.read_csv(INPUT/file) for file in ("models.csv","cool_models.csv")])
    CACHE.mkdir(exist_ok=True)
    ok=True
    for name in names:
        row=manifest[manifest.name==name].iloc[0]
        path=CACHE/name
        if not path.exists():
            try:
                ans=requests.get(row.url,timeout=(12,90))
                ans.raise_for_status()
                raw=ans.content
            except requests.RequestException as exc:
                print(name,type(exc).__name__,exc,flush=True)
                ok=False
                break
            if name=="xpdr3.zip":
                read_xp(raw)
            else:
                assert hashlib.sha256(raw).hexdigest()==row.sha256
            path.write_bytes(raw)
            print(name,len(raw),flush=True)
            time.sleep(2)
        elif name=="xpdr3.zip":
            read_xp(path.read_bytes())
        else:
            assert hashlib.sha256(path.read_bytes()).hexdigest()==row.sha256
    return ok


def atmos(t):
    return f"lte0{t}-5.00-0.0.PHOENIX-ACES-AGSS-COND-2011-SpecInt.fits"


if __name__=="__main__":
    if "--phoenix" in sys.argv:
        names=[atmos(t) for t in (3200,2600,2800,3000)]
    else:
        names=["tess.csv","xpdr3.zip"]
    if not get(names):
        raise SystemExit(1)
