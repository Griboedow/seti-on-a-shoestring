"""Stage A selects one prediction per star. Stage B can only score that prediction."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import hashlib
import io
import json
import os
import sys
import time

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd
from receiver import Exposure, HERE, score

ROOT = HERE.parents[1]
VISITS = HERE.parent/"joint_visits"
SOURCES = ("protocol.md", "survey.py", "receiver.py", "../optical_blind/detector.py",
           "../../facets/early_files.csv", "../../facets/late_files.csv",
           "../../sync/manifest_discovery.csv", "../../sync/manifest_holdout.csv",
           "../joint_visits/selection.csv", "forecast.csv", "training.csv", "models.json.gz")


def digest(path):
    data = path.read_bytes()
    if path.suffix != ".gz":
        data = data.replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def verify_lock():
    meta = json.loads((HERE/"lock.json").read_text())
    for p in SOURCES:
        if digest(HERE/p) != meta["hashes"][p]:
            raise ValueError(f"Changed input {p}")
    return meta


def manifests(stage):
    hosts = pd.read_csv(ROOT/f"facets/{'early' if stage == 'A' else 'late'}_files.csv")
    a, b = [pd.read_csv(ROOT/f"sync/manifest_{k}.csv") for k in ("discovery", "holdout")]
    old = pd.concat([a[a.TICID.isin(b.TICID)], b]).sort_values(["TICID", "sector"])
    assert not old.duplicated(["TICID", "sector"]).any()
    replay = old[old.TICID.duplicated() == (stage == "B")]
    sel = pd.read_csv(VISITS/"selection.csv")
    if stage == "A":
        fresh = a[a.TICID.isin(sel.TICID)]
    else:
        fresh = pd.read_csv(VISITS/"manifest.csv")
    key = "sector_"+stage.lower()
    assert sorted(zip(fresh.TICID, fresh.sector)) == sorted(zip(sel.TICID, sel[key]))
    assert len(set(hosts.TICID) | set(fresh.TICID) | set(replay.TICID)) == 775
    rows = pd.concat([hosts.assign(sample="hosts"), replay.assign(sample="replay"),
                      fresh.assign(sample="new")], ignore_index=True)
    assert not rows.duplicated(["TICID", "sector"]).any()
    return rows.sort_values(["TICID", "sector"]).reset_index(drop=True)


def original(r):
    cache = {"hosts": ROOT/"facets/scratch", "replay": ROOT/"sync/cache",
             "new": VISITS/"scratch" if r.get("later") else ROOT/"sync/cache"}[r["sample"]]
    name = f"lc_{r['TICID']}_{r['sector']}"
    keys = ("cad", "time", "flag", "pdc", "sap", "background")
    if (cache/(name+".npz")).is_file():
        with np.load(cache/(name+".npz"), allow_pickle=False) as data:
            assert str(data["sha256"]) == r["sha256"]
            assert int(data["TICID"]) == r["TICID"] and int(data["sector"]) == r["sector"]
            return [data[k] for k in keys]
    import requests
    from astropy.io import fits
    path = HERE/"scratch"/(name+".fits")
    path.parent.mkdir(exist_ok=True)
    if path.exists():
        blob = path.read_bytes()
    else:
        resp = requests.get(r["url"], timeout=100)
        resp.raise_for_status()
        blob = resp.content
    if hashlib.sha256(blob).hexdigest() != r["sha256"]:
        raise ValueError(name)
    if not path.exists():
        path.write_bytes(blob)
    with fits.open(io.BytesIO(blob), memmap=False) as file:
        assert int(file[0].header["TICID"]) == r["TICID"] and file[0].header["SECTOR"] == r["sector"]
        assert abs(86400*file[1].header["TIMEDEL"]-120) < .1
        names = ("CADENCENO", "TIME", "QUALITY", "PDCSAP_FLUX", "SAP_FLUX", "SAP_BKG")
        return [file[1].data[k].astype("i8" if i in (0, 2) else "f8") for i, k in enumerate(names)]


def load(r):
    if not r["crowd"] >= .8:
        return None
    cad, t, flags, pdc, sap, sky = original(r)
    vals = np.stack((pdc, sap, sky)).astype(float)
    keep = (flags == 0) & np.isfinite(t) & np.isfinite(vals).all(axis=0)
    assert len(cad) == r["n"] and (np.diff(cad) > 0).all()
    if not keep.any():
        return Exposure(np.array([], int), np.array([]), vals[:, keep], r["crowd"])
    cad, t = cad[keep], t[keep]
    assert (np.diff(t) > 0).all()
    return Exposure(cad-cad[0], (t-t[0])*720+.5, vals[:, keep], r["crowd"])


def worker(task):
    r, a, model = task
    out = {k: r[k] for k in ("TICID", "sector", "sample", "crowd")}
    if r["status"] != "ok":
        return dict(out, status="absent"), None
    if a is not None and model is None:
        return dict(out, status="no_A"), None
    if a is not None:
        r["later"] = True
        assert r["sector"] > a["sector"]
        out["sector_a"] = a["sector"]
    result, fit = score(load(r), a, model)
    return dict(out, **result), fit if a is None else None


def write_table(file, rows):
    pd.DataFrame.from_records(rows).to_csv(HERE/file, index=False, lineterminator="\n",
                                          float_format="%.13g")


def candidates(rows):
    return min(rows, key=lambda x: (-x.get("votes", -1), -x.get("power", -1.), x["sector"]))


def run(stage):
    if stage == "B":
        verify_lock()
        fits = json.loads(gzip.decompress((HERE/"models.json.gz").read_bytes()))
    elif stage != "A":
        raise ValueError(stage)
    rows = manifests(stage).to_dict("records")
    inputs = [(r, None, None) if stage == "A" else (r, *fits[str(r["TICID"])]) for r in rows]
    start = time.monotonic()
    with ProcessPoolExecutor(max_workers=5) as pool:
        out = list(pool.map(worker, inputs, chunksize=8))
    records = [d for d, _ in out]
    print(stage, len(out), round(time.monotonic()-start, 1), Counter(d["status"] for d in records))
    if stage == "A":
        by_tic = {}
        for d in records:
            by_tic.setdefault(d["TICID"], []).append(d)
        chosen = {tic: candidates(g) for tic, g in by_tic.items()}
        saved = {str(d["TICID"]): [d, fit] for d, fit in out if chosen[d["TICID"]] is d}
        assert len(saved) == 775
        write_table("training.csv", records)
        write_table("forecast.csv", list(chosen.values()))
        payload = json.dumps(saved, separators=(",", ":"), allow_nan=False).encode()
        (HERE/"models.json.gz").write_bytes(gzip.compress(payload, mtime=0))
        meta = {"stars": len(saved), "hashes": {p: digest(HERE/p) for p in SOURCES}}
        (HERE/"lock.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf-8", newline="\n")
        print("A lock", digest(HERE/"lock.json"), flush=True)
    else:
        write_table("validation.csv", records)
        print(Counter(r.get("joint") for r in records))


if __name__ == "__main__":
    run(sys.argv[1])
