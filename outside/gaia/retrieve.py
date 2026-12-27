"""Rebuild paired DR4 times and log fluxes from DataLink and prior acceptance flags."""
import hashlib
import io
from pathlib import Path
import time
import zipfile

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
SOURCES = {"photometry": 1005873614080407296, "neighbor": 1005873579719940736}
BANDS = ["g", "bp", "rp"]


def download(sid):
    scratch = ROOT/"scratch"
    scratch.mkdir(exist_ok=True)
    file = scratch/f"{sid}.fits"
    if not file.exists():
        params = dict(VALID_DATA="false", ID=str(sid), RELEASE="Gaia DR4",
                      DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="fits",
                      RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", USE_ZIP_ALWAYS="true")
        for pause in [0, 3, 10, 30]:
            time.sleep(pause)
            try:
                response = requests.get("https://gea.esac.esa.int/data-server/data",
                                        params=params, timeout=(15,80))
                response.raise_for_status()
                with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
                    key, = [k for k in archive.namelist() if k.endswith(".fits")]
                    buf = archive.read(key)
                assert set(fits.getdata(io.BytesIO(buf), 1)["source_id"]) == {sid}
                file.write_bytes(buf)
                break
            except (requests.RequestException, zipfile.BadZipFile) as exc:
                print(type(exc).__name__, sid, flush=True)
                if pause == 30:
                    raise
    return file


def read(name, sid):
    file = download(sid)
    d = fits.getdata(file, 1)
    assert set(d["source_id"]) == {sid}
    prior = pd.read_csv(PROJECT/f"chromosphere/{name}.csv",
                        usecols=["transit_id", "eligible", "bjd_tdb"])
    assert set(d["transit_id"]) == set(prior.transit_id)
    data = pd.DataFrame({"transit_id": d["transit_id"].astype("int64")})
    data["row"] = np.arange(len(data))
    data = data.merge(prior[prior.eligible], on="transit_id", validate="one_to_one")
    keep = data.row.to_numpy()
    for k in BANDS:
        t = d[k+"_obs_time"][keep].astype(float)
        f = d[k+"_flux"][keep].astype(float)
        assert np.all(np.isfinite(t) & np.isfinite(f) & (f > 0))
        data["t_"+k] = Time(t+2455197.5, format="jd", scale="tcb").tdb.jd
        data[k] = np.log(f/np.median(f))
    assert abs(data.t_g-data.bjd_tdb).max() < 1e-8
    data = data.sort_values("t_g")
    data["group"] = (data.t_g.diff()>1).cumsum()
    data["source"] = name
    meta = dict(source=name, id=sid, n=len(d), accepted=len(data),
                sha256=hashlib.sha256(file.read_bytes()).hexdigest())
    return meta, data.drop(columns=["row","eligible","bjd_tdb"])


if __name__ == "__main__":
    parts = [read(k, sid) for k,sid in SOURCES.items()]
    pd.DataFrame([x[0] for x in parts]).to_csv(ROOT/"archive.csv",index=False)
    pd.concat([x[1] for x in parts]).to_csv(ROOT/"epochs.csv",index=False,float_format="%.16g")
