"""Select settings within A then test the unchanged predictions in later visits."""
from concurrent.futures import ProcessPoolExecutor
import os
import sys

for env in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[env] = "1"

import pandas as pd

from model import HERE, TRACKS, MIN, learn, apply
from records import bank, csv, dump, lock, panel, read_visit

COMMON = ["protocol.md", "model.py", "run_search.py", "records.py",
          "../joint_optical/receiver.py", "../joint_optical/survey.py","../optical_blind/detector.py"]
OLD = ["../../facets/early_files.csv", "../../facets/late_files.csv",
       "../../sync/manifest_discovery.csv", "../../sync/manifest_holdout.csv",
       "../joint_visits/selection.csv", "../joint_visits/manifest.csv"]


def inputs(group):
    src = OLD if group == "old" else ["../grammar_visits/selection.csv", "../grammar_visits/A.csv"]
    return COMMON+src+[group+"_models.json.gz", group+"_A.csv"]


def worker(task):
    r, fits = task
    out = []
    v = read_visit(r) if fits is None or fits else None
    if fits is None:
        fits = learn(v)
        discovery = True
    else:
        discovery = False
    for t in TRACKS:
        row = dict(TICID=r["TICID"], sector=r["sector"], sample=r["sample"], track=t)
        if t not in fits:
            row.update(status="coverage" if discovery else "no_A", passed=False)
        elif discovery:
            f = fits[t]
            row.update({k: val for k, val in f.items() if k not in ("track", "table")})
            row.update(status="usable", passed=f["margin"] >= MIN)
        else:
            row.update(apply(v, fits[t])[0])
        out.append(row)
    return out, fits if discovery else None


def main(group, stage):
    rows = panel(group, stage)
    path = HERE/(group+"_lock.json")
    if stage != "A":
        lock(path, inputs(group))
        if stage == "C":
            lock(HERE/"confirm_lock.json")
        fits = bank(group)
    tasks = [(r, None if stage == "A" else fits[str(r["TICID"])]) for r in rows]
    with ProcessPoolExecutor(max_workers=5) as pool:
        results = list(pool.map(worker, tasks, chunksize=4))
    records = [row for result, _ in results for row in result]
    csv(group+"_"+stage+".csv", records)
    if stage == "A":
        saved = {str(r["TICID"]): models for r, (_, models) in zip(rows, results, strict=True)}
        dump(HERE/(group+"_models.json.gz"), saved)
        lock(path, inputs(group))
    d = pd.DataFrame(records)
    print(group, stage, d.groupby(["track", "status"]).passed.agg(["size", "sum"]).to_string(), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
