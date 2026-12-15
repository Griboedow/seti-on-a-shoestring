"""Download exactly one stage, validating every short-cadence product."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from sources import HERE, SCR, PLAN, get, table, pin

FROZEN = ["design.json", "protocol.md", "fetch.py", "cycles.py", "grid.py",
          "validation.py", "A_files.csv", "A_template.csv", "A_cycles.csv", "forecast.csv"]


def read(r):
    path = SCR/r.product
    assert path.stat().st_size == r.bytes
    with fits.open(path, memmap=False) as f:
        h = f[0].header
        assert h["KEPLERID"] == r.kic and h["OBSMODE"].lower().startswith("short")
        data = f[1].data
        t = np.asarray(data["TIME"], float)
        cad = np.asarray(data["CADENCENO"], int)
        flags = data["SAP_QUALITY"]
        y, z = (np.array(data[k], float) for k in ("SAP_FLUX", "PDCSAP_FLUX"))
        keep = (flags == 0) & np.isfinite(t+y+z) & (y > 0) & (z > 0)
        assert np.all(np.diff(cad) > 0) and np.all(np.diff(t[keep]) > 0)
        sample = np.median(np.diff(t[keep])/np.diff(cad[keep]))*86400
        assert 58.80 < sample < 58.90
        row = dict(kic=r.kic, product=r.product, quarter=h["QUARTER"], release=h["DATA_REL"],
                   n=len(t), kept=int(keep.sum()), start=t[keep][0], end=t[keep][-1],
                   cadence=sample, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    return row, (t[keep], cad[keep], y[keep], z[keep])


def download(r):
    path = SCR/r.product
    if not path.exists():
        blob = get(r.url)
        assert len(blob) == r.bytes
        path.write_bytes(blob)
    return read(r)[0]


def selection(stage):
    assert stage in ("A", "B", "C")
    pin("design.json", PLAN)
    if stage != "A":
        pin("lock.json", FROZEN)
    df = pd.read_csv(HERE/"selection.csv")
    return df[df.stage == stage]


def fetch(stage):
    SCR.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        frame = pd.DataFrame(pool.map(download, selection(stage).itertuples()))
    print(table(frame, stage+"_files").groupby("kic")[["n", "kept"]].sum(), flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        fetch(key)
