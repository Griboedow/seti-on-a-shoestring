"""Fit and freeze all nominal slots on the initial visit. Reuse unchanged in two others."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import hashlib
import json
import sys
import pandas as pd
import numpy as np
from slots import HERE, SCR, PANELS, flux, partition, cases, Library, calibrate, forecast, evaluate

PLAN = ["protocol.md","survey.py","slots.py"]+[
    f"../{folder}/{key}.csv" for folder in PANELS.values() for key in ("selection", "A", "B", "C")]
FROZEN = ["plan.json","A.csv","models.json"]


def pin(name, files, create=False):
    f = HERE/name
    items = {key:hashlib.sha256((HERE/key).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
             for key in files}
    if not f.exists() and create:
        f.write_bytes((json.dumps(items, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == items


def save(name, table):
    f = HERE/(name+".csv")
    if not f.exists():
        table.to_csv(f, index=False, lineterminator="\n", float_format="%.12g")
    pd.testing.assert_frame_equal(pd.read_csv(f), table, check_exact=False,
                                  check_dtype=False, atol=1e-10, rtol=2e-6)


@lru_cache(maxsize=3)
def panel(stage):
    out = {}
    for group, folder in PANELS.items():
        src = HERE.parent/folder
        table = pd.read_csv(src/(stage+".csv"))
        match = pd.read_csv(src/"selection.csv")
        assert sorted(zip(table.TICID, table.sector)) == sorted(zip(
            match[match.stage == stage].TICID, match[match.stage == stage].sector))
        for r in table.to_dict("records"):
            k = str(r["TICID"])
            assert k not in out
            out[k] = dict(group=group, **r)
    assert len(out) == 320
    return out


def library(x):
    if x is None:
        return None
    fit = cases(partition(x, "train"))
    if len(fit["t"]) < 1500:
        return None
    return Library(fit)


def learn(x, lib):
    if lib is None:
        return None
    cal = cases(partition(x, "cal"))
    if len(cal["t"]) < 700:
        return None
    return calibrate(lib, cal)


def schedule_for(x, lib, params, part):
    if params is None or x is None or lib is None:
        return None
    data = cases(partition(x, part))
    if len(data["t"]) < 64:
        return None
    return data, forecast(lib, params, data)


def job(item):
    key, stage, params = item
    r = panel(stage)[key]
    info = dict(TICID=r["TICID"], group=r["group"], sector=r["sector"])
    a = flux(panel("A")[key])
    lib = library(a)
    if stage == "A":
        params = learn(a, lib)
    x = a if stage == "A" else flux(r)
    result = schedule_for(x, lib, params, "discovery" if stage == "A" else "all")
    if result is None:
        return dict(**info, status="no_model" if params is None else "gap",
                    covered=False, timed=False, nonlinear=False, signal=False), params
    sample, pred = result
    row = evaluate(sample, pred, params)
    # Local cache only. Never used for fitting later slots.
    np.savez_compressed(SCR/f"{key}_{stage}.npz", **sample, **pred)
    return dict(**info, status="ok", **row), params


def run(stage):
    pin("plan.json", PLAN, stage == "A")
    dest = HERE/"models.json"
    frozen = {}
    if stage != "A":
        pin("lock.json", FROZEN)
        frozen = json.loads(dest.read_text())
    SCR.mkdir(parents=True, exist_ok=True)
    jobs = [(key, stage, frozen.get(key)) for key in sorted(panel(stage), key=int)]
    result, models = [], {}
    with ProcessPoolExecutor(max_workers=4) as pool:
        for i, (row, model) in enumerate(pool.map(job, jobs)):
            result.append(row)
            models[str(row["TICID"])] = model
            if (i+1) % 80 == 0:
                print(stage, i+1, len(jobs), flush=True)
    table = pd.DataFrame(result)
    save(stage, table)
    if stage == "A":
        if not dest.exists():
            dest.write_bytes((json.dumps(models, indent=2, allow_nan=False)+"\n").encode())
        assert models == json.loads(dest.read_text())
        pin("lock.json", FROZEN, True)
    print(stage, table.groupby("group")[["n","slots","covered","timed","nonlinear","signal"]].sum(), flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        assert key in ("A", "B", "C")
        run(key)
