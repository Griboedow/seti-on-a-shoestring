"""Read a pinned sample of disjoint TESS visits without altering the source cache."""
from dataclasses import dataclass
import hashlib
import io
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SYNC = HERE.parents[1] / "sync"
KEYS = dict(cad="CADENCENO", flag="QUALITY", time="TIME", pdc="PDCSAP_FLUX",
            sap="SAP_FLUX", sky="SAP_BKG")


def visits():
    df = pd.read_csv(SYNC / "manifest_holdout.csv").sort_values(["TICID", "sector"])
    assert not df.duplicated(["TICID", "sector"]).any()
    counts = df.groupby("TICID").size()
    last_two = df[df.TICID.isin(counts[counts >= 2].index)].groupby("TICID").tail(2)
    a = last_two.iloc[::2].set_index("TICID")
    b = last_two.iloc[1::2].set_index("TICID")
    assert len(a) == 93 and a.index.equals(b.index) and (a.sector < b.sector).all()
    assert a.status.eq("ok").all() and b.status.eq("ok").all()
    return a, b


def read(row):
    tic, sector = int(row.name), int(row.sector)
    cached = SYNC / "cache" / f"lc_{tic}_{sector}.npz"
    if cached.exists():
        with np.load(cached, allow_pickle=False) as f:
            assert str(f["sha256"]) == row.sha256 and int(f["TICID"]) == tic
            assert int(f["sector"]) == sector and len(f["cad"]) == row.n
            return {k: f["background" if k == "sky" else k] for k in KEYS}

    import requests
    from astropy.io import fits
    path = HERE / "scratch" / f"{tic}_{sector}.fits"
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        raw = path.read_bytes()
    else:
        response = requests.get(row.url, timeout=90)
        response.raise_for_status()
        raw = response.content
    if hashlib.sha256(raw).hexdigest() != row.sha256:
        raise ValueError(f"Unexpected archive product for TIC {tic} sector {sector}")
    if not path.exists():
        path.write_bytes(raw)
    with fits.open(io.BytesIO(raw), memmap=False) as hd:
        assert hd[0].header["TICID"] == tic and hd[0].header["SECTOR"] == sector
        assert abs(hd[1].header["TIMEDEL"]*86400 - 120) < 0.1
        return {k: hd[1].data[v].astype("i8" if k in ("cad", "flag") else "f8")
                for k, v in KEYS.items()}


@dataclass
class Visit:
    cad: np.ndarray
    values: np.ndarray
    crowd: float

    @classmethod
    def load(cls, row):
        x = read(row)
        values = np.stack([x[k] for k in ("pdc", "sap", "sky")])
        keep = (x["flag"] == 0) & np.isfinite(x["time"]) & np.isfinite(values).all(axis=0)
        assert (np.diff(x["cad"]) > 0).all()
        return cls(x["cad"][keep] - x["cad"][0], values[:, keep], float(row.crowd))
