"""Learn on A, apply unchanged choices to B and C, and record all coverage."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import os
import sys
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd
from signals import MODES, TRACKS, learn, evaluate

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"grammar_optical"))
from model import represent, Exposure
from records import original

PANELS = {"active": "return_visits", "hosts": "grammar_visits"}
TOOLKIT = ["protocol.md", "survey_paths.py", "signals.py", "../grammar_optical/model.py",
           "../joint_optical/receiver.py", "../optical_blind/detector.py", "../grammar_optical/records.py"]
A_FILES = TOOLKIT + ["A.csv", "models.json"] + [
    f"../{folder}/{name}.csv" for folder in PANELS.values() for name in ("selection", "A")]
B_FILES = ["A_lock.json", "B.csv"] + [f"../{folder}/B.csv" for folder in PANELS.values()]


def lock(name, files, create=False):
    path = HERE/(name+"_lock.json")
    hashes = {f: hashlib.sha256((HERE/f).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for f in files}
    if create and not path.exists():
        path.write_bytes((json.dumps(hashes, indent=2)+"\n").encode())
    if json.loads(path.read_text(encoding="utf-8")) != hashes:
        raise ValueError(f"{name} inputs have changed")


def write(name, rows):
    pd.DataFrame.from_records(rows).to_csv(HERE/(name+".csv"), index=False, float_format="%.13g",
                                          lineterminator="\n")


def panel(stage):
    out = {}
    for group, folder in PANELS.items():
        src = HERE.parent/folder
        rows = pd.read_csv(src/(stage+".csv")).sort_values("TICID")
        sel = pd.read_csv(src/"selection.csv").query("stage == @stage").sort_values("TICID")
        assert list(zip(rows.TICID, rows.sector)) == list(zip(sel.TICID, sel.sector))
        for r in rows.to_dict("records"):
            assert r["TICID"] not in out
            out[r["TICID"]] = dict(r, group=group, stage=stage)
    assert len(out) == 320
    return out


def visit(r):
    if r["status"] != "ok" or not r["crowd"] >= .8:
        return None
    path = HERE.parent/PANELS[r["group"]]/"scratch"/f"lc_{r['TICID']}_{r['sector']}.npz"
    if path.exists():
        with np.load(path, allow_pickle=False) as z:
            assert str(z["sha256"]) == r["sha256"]
            assert (int(z["TICID"]), int(z["sector"])) == (r["TICID"], r["sector"])
            cols = [z[k] for k in ("cad", "time", "flag", "pdc", "sap", "background")]
    else:
        cols = original(dict(r, sample="new", later=True))
    cad, t, flags, *values = cols
    y = np.stack(values).astype(float)
    assert len(t) == r["n"] and (np.diff(cad) > 0).all()
    ok = (flags == 0) & np.isfinite(t) & np.isfinite(y).all(axis=0)
    if ok.sum() < 1024:
        return None
    times = (t[ok]-t[ok][0])*720+.5
    assert (np.diff(times) > 0).all()
    return Exposure(cad[ok]-cad[0], times, y[:, ok], r["crowd"])


def test(a, b, rules):
    result = {}
    views = {f["mode"]: None for f in rules.values()}
    for mode in views:
        views[mode] = represent(b, mode)
    for track, f in rules.items():
        train = represent(a, f["mode"])[0] if track == "horizon" else None
        stats = evaluate(views[f["mode"]], track, f, training=train)
        if stats is not None:
            result[track] = stats
    return result


def job(task):
    r, a, rules = task
    v = visit(r)
    if a is None:
        stats = learn({m: represent(v, m) for m in MODES})
        rules = {t: {k: item[k] for k in ("mode", "period", "mask")} for t, item in stats.items()}
    else:
        stats = test(visit(a) if "horizon" in rules else None, v, rules)
    records = []
    for track in TRACKS:
        default = "no_A" if a is not None and track not in rules else "coverage"
        records.append(dict(TICID=r["TICID"], sector=r["sector"], group=r["group"],
                            track=track, **stats.get(track, dict(status=default, passed=False))))
    return records, rules


def models():
    return json.loads((HERE/"models.json").read_text(encoding="utf-8"))


def run(stage):
    assert stage in ("A", "B", "C")
    if stage != "A":
        lock("A", A_FILES)
    if stage == "C":
        lock("confirm", B_FILES)
    a = panel("A")
    src = panel(stage)
    bank = models() if stage != "A" else {}
    tasks = [(r, None if stage == "A" else a[k], bank.get(str(k))) for k, r in src.items()]
    with ProcessPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(job, tasks, chunksize=2))
    rows = [r for scores, _ in results for r in scores]
    write(stage, rows)
    if stage == "A":
        bank = {str(k): f for k, (_, f) in zip(src, results, strict=True)}
        (HERE/"models.json").write_bytes((json.dumps(bank, allow_nan=False)+"\n").encode())
        lock("A", A_FILES, True)
    elif stage == "B":
        lock("confirm", B_FILES, True)
    print(stage, pd.DataFrame(rows).groupby(["group", "track", "status"]).passed.agg(["sum", "size"]))


if __name__ == "__main__":
    run(sys.argv[1])
