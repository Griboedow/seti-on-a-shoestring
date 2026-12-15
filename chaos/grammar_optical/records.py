"""Fixed visit panels. All light curves are read from source-identified products."""
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from model import HERE, PARENT, Exposure

sys.path.insert(0, str(PARENT/"joint_optical"))
from survey import manifests, original

VISITS = PARENT/"grammar_visits"
ROOT = PARENT.parent


def panel(group, stage):
    if group == "nearby":
        d = pd.read_csv(VISITS/(stage+".csv"))
        info = pd.read_csv(VISITS/"selection.csv")
        subset = info[info.stage == stage]
        assert sorted(zip(d.TICID, d.sector)) == sorted(zip(subset.TICID, subset.sector))
        d["sample"] = group
    elif group == "old" and stage in ("A", "B"):
        d = manifests(stage)
        d["miss"] = ~((d.status == "ok") & (d.crowd >= .8))
        d = d.sort_values(["TICID", "miss", "sector"]).drop_duplicates("TICID")
    else:
        raise ValueError((group, stage))
    d["later"] = stage != "A"
    assert d.TICID.nunique() == len(d) == {"nearby": 182, "old": 775}[group]
    return d.sort_values("TICID").to_dict("records")


def read_visit(r):
    if r["status"] != "ok" or not r["crowd"] >= .8:
        return None
    if r["sample"] == "nearby":
        path = VISITS/"scratch"/f"lc_{r['TICID']}_{r['sector']}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as x:
                assert str(x["sha256"]) == r["sha256"]
                assert int(x["TICID"]) == r["TICID"] and int(x["sector"]) == r["sector"]
                cols = [x[k] for k in ("cad", "time", "flag", "pdc", "sap", "background")]
        else:
            # The original loader also provides an HTTPS fallback with digest check.
            cols = original(dict(r, sample="new"))
    else:
        cols = original(r)
    cad, t, flags, pdc, sap, sky = cols
    assert len(cad) == r["n"] and (np.diff(cad) > 0).all()
    vals = np.stack((pdc, sap, sky)).astype(float)
    keep = (flags == 0) & np.isfinite(t) & np.isfinite(vals).all(axis=0)
    if keep.sum() < 512:
        return None
    axis = cad[keep]-cad[0]
    t = t[keep]
    assert (np.diff(t) > 0).all()
    return Exposure(axis, (t-t[0])*720+.5, vals[:, keep], float(r["crowd"]))


def dump(path, values):
    data = (json.dumps(values, allow_nan=False, separators=(",", ":"))+"\n").encode()
    if path.suffix == ".gz":
        data = gzip.compress(data, mtime=0)
    path.write_bytes(data)


def bank(group):
    return json.loads(gzip.decompress((HERE/f"{group}_models.json.gz").read_bytes()))


def digest(path):
    b = path.read_bytes()
    if path.suffix != ".gz":
        b = b.replace(b"\r\n", b"\n")
    return hashlib.sha256(b).hexdigest()


def lock(path, names=None):
    if names is not None:
        values = {n: digest(HERE/n) for n in names}
        if not path.exists():
            dump(path, values)
    data = json.loads(path.read_text(encoding="utf-8"))
    if names is not None and set(names) != set(data):
        raise ValueError("Wrong set of frozen inputs")
    for n, h in data.items():
        if digest(HERE/n) != h:
            raise ValueError("Check frozen input "+n)


def csv(name, rows):
    pd.DataFrame.from_records(rows).to_csv(HERE/name, index=False, lineterminator="\n",
                                          float_format="%.13g")
