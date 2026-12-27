"""Small deterministic tables and shared paths for the polar scan search."""

import gzip
import hashlib
import time
from pathlib import Path

import pandas as pd
import requests
from astropy.utils import iers

iers.conf.auto_download = False
ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
TIMES = "https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv"
LIST = "https://tess.mit.edu/public/target_lists/2m/all_targets_S{:03d}_v1.csv"
DTYPE = {
    "cluster_id": str,
    "scan_id": str,
    "cc_flags": str,
    "moon_masked": str,
    "var_flg": str,
    "ph_qual": str,
}


def log(*args):
    print(time.strftime("%T", time.gmtime()), *args, flush=True)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def write(d, name):
    buf = d.to_csv(index=False, float_format="%.15g", lineterminator="\n").encode()
    out = ROOT / name
    data = gzip.compress(buf, mtime=0) if out.suffix == ".gz" else buf
    lock = ROOT / "predictions.sha256"
    if lock.exists():
        for line in lock.read_text().splitlines():
            old, frozen = line.split()
            if name == frozen and sha(data) != old:
                raise RuntimeError(f"Refusing to overwrite the locked {name}. Use a separate copy.")
    out.write_bytes(data)


def read(name):
    return pd.read_csv(ROOT / name, dtype=DTYPE)


def schedule():
    d = read("times.csv")
    out = {}
    for i, g in d.groupby("sector"):
        out[i] = g[["start", "end"]].to_numpy()
    return out


def upload(block, query, id_col, tag, limit=80000):
    data = block[[id_col, "ra", "dec"]].copy()
    data.columns = ["idx_in", "ra_in", "dec_in"]
    csv = data.to_csv(index=False, float_format="%.9f", lineterminator="\n").encode()
    key = sha(query.encode() + csv)
    f = SCR / (tag + "_" + key[:16] + ".csv.gz")
    if not f.exists():
        for delay in [1.5, 8, 24]:
            time.sleep(delay)
            try:
                r = requests.post(
                    TAP,
                    data={
                        "REQUEST": "doQuery",
                        "LANG": "ADQL",
                        "QUERY": query,
                        "FORMAT": "csv",
                        "UPLOAD": "pos,param:table",
                        "MAXREC": limit,
                    },
                    files={"table": ("pos.csv", csv, "text/csv")},
                    timeout=(12, 160),
                )
                if r.status_code in (429, 503):
                    time.sleep(75)
                r.raise_for_status()
                if b"idx_in" not in r.content[:1500]:
                    raise ValueError(r.text[:125])
                f.write_bytes(gzip.compress(r.content, mtime=0))
                break
            except requests.RequestException as e:
                log(tag, type(e).__name__)
                if delay == 24:
                    raise
    d = pd.read_csv(f, dtype=DTYPE)
    assert len(d) < limit and d.idx_in.isin(block[id_col]).all()
    log(tag, len(block), len(d), key[:8])
    return d.rename(columns={"idx_in": id_col}), {
        "stage": tag,
        "sha256": key,
        "inputs": len(block),
        "rows": len(d),
    }
