"""A restricted search for low pair information and transferable longer memory."""
from concurrent.futures import ProcessPoolExecutor
import os
import sys
for env in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np
import pandas as pd

from model import HERE, MODES, MIN, words, logref, fit, uniform, metrics, represent, apply
from records import csv, dump, bank, panel, lock, read_visit
from controls import compare

LIMIT = .04
EXTRA = ["revision.md", "weak.py", "controls.py", "markov.py", "challenge.py",
         "injection_plan.md", "injections.csv", "old_B_controls.csv", "old_B.csv", "old_lock.json",
         "nearby_lock.json", "nearby_weak_A.csv", "nearby_weak_models.json.gz"]


def pair_info(x, k):
    return float(np.log2(k)+np.mean(logref(words(x, k, 1), k, 1, "memory")))


def learn_weak(v):
    best = None
    status = "coverage"
    for mode in MODES:
        obs = represent(v, mode)
        if obs is None:
            continue
        status = "strong_pairs"
        y, pos, period = obs
        n = len(pos)//2
        tr = uniform(y[:2, :n])
        te = uniform(y[:, n:])
        for k in (2, 3, 4):
            train = (k*tr).astype(int)
            test = (k*te).astype(int)
            info = max(pair_info(x, k) for x in (*train, *test[:2]))
            if info > LIMIT:
                continue
            fits = []
            for d in (2, 3):
                table = fit(words(train[0], k, d), pos[:n], k, d)[0]
                results = metrics(words(test, k, d), pos[n:], k, d, "memory", table)
                fits.append(dict(k=k, d=d, track="memory", info=info, mode=mode,
                                 chunks=len(pos), period=period, **results))
            choice = fits[int(fits[1]["margin"] > fits[0]["margin"]+.03)]
            if best is None or choice["margin"] > best[0]["margin"]:
                best = (choice, y[0], pos)
    if best is None:
        return None, dict(status=status, passed=False)
    r, y, pos = best
    k, d = r["k"], r["d"]
    table = fit(words((k*uniform(y)).astype(int), k, d), pos, k, d)[0]
    return dict(r, table=table.tolist()), dict(r, status="usable", passed=r["margin"] >= MIN)


def test_weak(v, f, seed):
    if f is None:
        return dict(status="no_rule", passed=False, clear=False)
    r, vals = apply(v, f, keep=True)
    r["clear"] = False
    if vals is not None:
        y = represent(v, f["mode"])[0]
        r["info"] = max(pair_info(x, f["k"]) for x in (f["k"]*uniform(y[:2])).astype(int))
        r["passed"] = r["passed"] and r["info"] <= LIMIT
        if r["passed"] and f["margin"] >= MIN:
            r.update(compare(f, vals, np.random.default_rng(seed), r["pdc"]))
    return r


def process(task):
    r, stage, f = task
    out = dict(TICID=r["TICID"], sector=r["sector"])
    if stage == "A":
        f, stats = learn_weak(read_visit(r))
    else:
        stats = test_weak(read_visit(r) if f is not None else None, f,
                          [117009, r["TICID"], r["sector"]])
    return dict(out, **stats), f


def run(stage):
    if stage != "A":
        lock(HERE/"revision_lock.json", EXTRA)
    if stage == "C":
        lock(HERE/"confirm_lock.json")
    fits = None if stage == "A" else bank("nearby_weak")
    rows = panel("nearby", stage)
    jobs = [(r, stage, None if fits is None else fits[str(r["TICID"])]) for r in rows]
    with ProcessPoolExecutor(max_workers=4) as pool:
        out = list(pool.map(process, jobs, chunksize=4))
    records = [r for r, f in out]
    csv(f"nearby_weak_{stage}.csv", records)
    if stage == "A":
        dump(HERE/"nearby_weak_models.json.gz", {str(r["TICID"]): f for r, f in out})
        lock(HERE/"revision_lock.json", EXTRA)
    print("weak", stage, pd.DataFrame(records).groupby("status").passed.agg(["size", "sum"]))


if __name__ == "__main__":
    run(sys.argv[1])
