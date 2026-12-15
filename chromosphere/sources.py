"""Shared archive access and orbit checks for LHS 1817."""

import hashlib
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time

CACHE = Path(__file__).resolve().parent / "scratch"
SOURCE_ID = 1005873614080407296
GAIA = "https://gea.esac.esa.int/data-server/data"
GAIA_QUERY = {
    "VALID_DATA": "false",
    "ID": str(SOURCE_ID),
    "RELEASE": "Gaia DR4",
    "DATA_STRUCTURE": "DATAMODEL_GAIA",
    "FORMAT": "fits",
    "RETRIEVAL_TYPE": "EPOCH_SPECTRUM_RVS",
    "USE_ZIP_ALWAYS": "true",
}
WINTERS = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TABLE_QUERY = {"-source": "J/AJ/159/290/table3", "-out.all": "", "-out.max": 500}
FAST = "https://oirsa.cfa.harvard.edu/getproduct/fast/data/fast/2015/2015.0218/0085.LSPMJ0605%2B6049.ms.fits"
LAMOST = "https://www.lamost.org/dr12/v2.0/spectrum/fits/"
LRS_IDS = [122215046, 199415046]
P, E_P = 0.30992678, 0.00000048
T0, E_T0 = 2458357.72859, 0.00029
C = 299792.458
WAVE = 846.0 + 0.025 * np.arange(961)
CA = np.array([850.035, 854.444, 866.452])


def download(name, url, params=None):
    CACHE.mkdir(exist_ok=True)
    file = CACHE / name
    if not file.exists():
        print(f"Retrieving {name}", flush=True)
        for wait in [0, 15, 60]:
            time.sleep(wait)
            try:
                reply = requests.get(url, params=params, timeout=(15, 140))
                reply.raise_for_status()
                valid = (b"PK",) if name.endswith(".zip") else (b"SIMPLE", b"\x1f\x8b")
                if name.endswith(".tsv"):
                    valid = (b"#",)
                if name.endswith(".csv"):
                    valid = (b"source_id,", b"solution_id,")
                if not reply.content.startswith(valid):
                    raise ValueError(f"{name} returned an unexpected format")
                file.write_bytes(reply.content)
                break
            except (ValueError, requests.RequestException) as exc:
                print(exc, flush=True)
                if wait == 60:
                    raise
        time.sleep(2)
    return file


def phase(t):
    return ((t - T0) / P) % 1


def phase_err(t):
    return np.hypot(E_T0 / P, (t - T0) * E_P / P**2)


def tracks(p):
    motion = 125.33 * np.sin(2 * np.pi * p)
    return -0.71 - motion, -0.71 + 0.27 / 0.80 * motion


def check_rvs():
    file = download("rvwinter.tsv", WINTERS, TABLE_QUERY)
    t, rv = np.array(
        [
            line.split("\t")[1:3]
            for line in file.read_text(encoding="utf-8").splitlines()
            if line.startswith("LHS 1817")
        ],
        float,
    ).T
    pred, _ = tracks(phase(t))
    print(
        "Winters comparison",
        len(rv),
        "velocities. Correct and reversed sign scatter in km/s",
        np.std(rv - pred),
        np.std(rv + pred),
    )
    assert len(rv) == 24 and np.std(rv - pred) < 1.5


def gaia():
    file = download("gaia_fits.zip", GAIA, GAIA_QUERY)
    with zipfile.ZipFile(file) as z:
        assert len(z.namelist()) == 1
        raw = z.read(z.namelist()[0])
    print("Gaia FITS SHA256", hashlib.sha256(raw).hexdigest())
    with fits.open(io.BytesIO(raw)) as hdus:
        d = hdus[1].data
        assert np.all(d["source_id"] == SOURCE_ID)
        keep = (
            (d["combined_ccds"] >= 2)
            & (d["deblended_ccds"] == 0)
            & ~d["is_contaminated"]
        )
        t = Time(d["obs_time_rv"] + 2455197.5, format="jd", scale="tcb").tdb.jd
        idx = np.argsort(t)
        idx = idx[keep[idx]]
        f = np.vstack(d["flux"]).astype(float)[idx]
        assert f.shape == (58, len(WAVE))
        assert np.all(d["normalisation_method"][idx] == 3)
        print(
            "Released, selected",
            len(t),
            len(idx),
            "transits. Missing samples",
            np.isnan(f).sum(),
        )
        return t[idx], f, d["transit_id"][idx].copy(), d["combined_ccds"][idx].copy()


def optical_files():
    for obsid in LRS_IDS:
        yield str(obsid), download(f"l{obsid}.fits", LAMOST + str(obsid))
    yield "FAST", download("fast.fits", FAST)
