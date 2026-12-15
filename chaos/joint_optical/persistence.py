"""Six additional visits to the only star with a recurring parity flag."""
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import gzip
import json
import sys

import numpy as np
import pandas as pd

from survey import HERE, VISITS, ROOT, load, verify_lock, write_table, digest
from receiver import GAIN, extract, codes, evaluate, ranks
from singles import at_period

TIC = 267537284
SECTORS = [35, 36, 61, 62, 87, 88]
PROBES = [7.3, 11.3, 15.3, 19.3]
FILES = ("persistence_plan.md", "persistence.py", "singles.py", "singles_plan.md",
         "singles.csv", "lock.json", "validation.csv", "../joint_visits/visits.csv",
         "../joint_visits/manifest.csv", "../../sync/archive.py")


def hashes():
    return {f: digest(HERE/f) for f in FILES}


def plan():
    x = pd.read_csv(VISITS/"visits.csv").query("TICID == @TIC")
    assert x.sector.tolist() == [34, *SECTORS, 89]
    return [SimpleNamespace(TICID=TIC, sector=int(r.sector), Camera=int(r.Camera), CCD=int(r.CCD))
            for r in x.iloc[1:-1].itertuples()]


def fetch():
    sys.path.insert(0, str(ROOT/"sync"))
    import archive
    archive.CACHE = VISITS/"scratch"
    archive.CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(archive.download, plan()))
    assert [r["sector"] for r in rows] == SECTORS
    path = HERE/"extra.csv"
    if path.exists():
        previous = pd.read_csv(path)
        for old, r in zip(previous.itertuples(), rows, strict=True):
            if old.status == "ok":
                assert old.sha256 == r.get("sha256")
    # Keep full metadata precision for later replay.
    pd.DataFrame(rows).to_csv(path, index=False, lineterminator="\n")
    print([(r["sector"], r["status"]) for r in rows])


def count(bits):
    stay = np.mean(bits[:, :-1] == bits[:, 1:])
    result = dict(stay=stay)
    for w in (5, 6, 7, 8):
        windows = np.lib.stride_tricks.sliding_window_view(bits, w, axis=1)
        result["measured"+str(w)] = np.mean(windows.sum(axis=-1) % 2)
        result["expected"+str(w)] = .5 if w % 2 else (1-(2*stay-1)**(w//2))/2
    return result


def test():
    saved = json.loads(gzip.decompress((HERE/"models.json.gz").read_bytes()))
    a, model = saved[str(TIC)]
    assert a["width"] == 6 and a["parity"] == 0
    rows = []
    for r in pd.read_csv(HERE/"extra.csv").to_dict("records"):
        v = load(dict(r, sample="new", later=True)) if r["status"] == "ok" else None
        for minutes in [2*a["period"], *PROBES]:
            out = dict(sector=r["sector"], minutes=minutes, probe=minutes in PROBES)
            rows.append(out)
            if v is None:
                out.update(status="missing")
                continue
            settings = at_period(v, minutes/2)
            y, pos = extract(v, settings)
            out.update(settings, chunks=len(pos))
            if len(pos) < 8:
                out.update(status="short")
                continue
            out.update(codes(y, pos, a))
            if "loss" not in out:
                out.update(status="words")
                continue
            gain = evaluate(model, ranks(y, "magnitude"))["score"]
            out.update(status="usable", pdc_pass=out["loss"] <= .18, gain=gain, law=gain >= GAIN,
                       **count(y[0] > 0))
    write_table("persistence.csv", rows)
    d = pd.DataFrame(rows)
    print(d.groupby(["probe", "status"]).size())
    print(d.groupby("sector").loss.agg(["min", "max"]))


if __name__ == "__main__":
    verify_lock()
    if sys.argv[1:] == ["freeze"]:
        with (HERE/"extra_lock.json").open("x", encoding="utf-8", newline="\n") as f:
            f.write(json.dumps(hashes(), indent=2)+"\n")
    else:
        if hashes() != json.loads((HERE/"extra_lock.json").read_text()):
            raise ValueError("Check diagnostic plan and inputs")
        {"fetch": fetch, "test": test}[sys.argv[1]]()
