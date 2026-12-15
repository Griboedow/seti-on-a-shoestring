"""Small noncommercial XMM-Newton reduction for offline scientific replay."""
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE/"scratch"/"P0761040101OMX000TIMESR0001.FTZ"
URL = "https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/0761040101/PPS/"+RAW.name
SHA256 = "000c4b3bb69390952c04579d47216df75cb3a9ed7981543cf44da039d782c387"
GROUP = {"A": range(6, 11), "B": range(11, 15), "C": range(15, 19)}
SIZE = [424, 433, 438, 440, 440, 418, 425, 440, 409, 440, 440, 417, 440]
DESIGN = ["protocol.md", "source.py", "receiver.py", "run.py"]
CHOICE = ["plan.json", "A.npz", "selection.json"]
FINAL = ["choice_lock.json", "B.npz", "C.npz", "exposures.csv", "checks.csv",
         "curve.csv", "decision.json"]


def record(name, data, create=False):
    f = HERE/name
    if create and not f.exists():
        f.write_bytes((json.dumps(data, indent=2, sort_keys=True, allow_nan=False)+"\n").encode())
    assert json.loads(f.read_text()) == data, name


def pin(name, names, create=False):
    out = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n", b"\n")
        out[key] = hashlib.sha256(b).hexdigest()
    record(name, out, create)


def table(name, frame, create=False):
    path = HERE/(name+".csv")
    if create and not path.exists():
        frame.to_csv(path, index=False, float_format="%.13g", lineterminator="\n")
    pd.testing.assert_frame_equal(pd.read_csv(path), frame, check_dtype=False,
                                  check_exact=False, atol=1e-10, rtol=2e-8)


def reduce(part, create=False):
    from astropy.io import fits
    pin("plan.json", DESIGN)
    if part != "A":
        pin("choice_lock.json", CHOICE)
    if create and not RAW.exists():
        import requests
        r = requests.get(URL, timeout=(15, 45))
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == SHA256
        RAW.parent.mkdir(exist_ok=True)
        RAW.write_bytes(r.content)
    b = RAW.read_bytes()
    assert len(b) == 71345 and hashlib.sha256(b).hexdigest() == SHA256
    result = {}
    with fits.open(io.BytesIO(gzip.decompress(b))) as h:
        assert h[0].header["OBJECT"] == "MV Lyr" and h[0].header["OBS_ID"] == "0761040101"
        head, data = h["RATE"].header, h["RATE"].data
        assert head["TIMEDEL"] == 10 and head["TIMEREF"] == "LOCAL"
        assert head["TIMESYS"] == "TT" and head["MJDREF"] == 50814.
        assert len(data) == sum(SIZE) and (data["FILTER"] == "UVW1").all()
        assert (np.diff(data["TIME"]) > 0).all()
        for exp in GROUP[part]:
            key = f"S{exp:03}"
            sub = data[data["EXPID"] == key]
            assert len(sub) == SIZE[exp-6] and (np.diff(sub["TIME"]) == 10).all()
            result[key] = np.stack([sub["TIME"], *(sub[k].astype(float)*10
                                                  for k in ["RATE", "ERROR", "BACKV", "BACKE"])])
    out = HERE/(part+".npz")
    if create and not out.exists():
        np.savez_compressed(out, **result)
    with np.load(out) as saved:
        assert set(result) == set(saved)
        for key in result:
            np.testing.assert_array_equal(saved[key], result[key])


def read(part):
    with np.load(HERE/(part+".npz")) as stored:
        assert stored.files == [f"S{i:03}" for i in GROUP[part]]
        for exp, key in zip(GROUP[part], stored.files):
            m = stored[key]
            assert m.shape == (5, SIZE[exp-6]) and (np.diff(m[0]) == 10).all()
            yield exp, m

