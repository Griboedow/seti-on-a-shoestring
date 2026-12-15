"""Build or reproduce the pinned Parkes longitude test, using one CPU thread."""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import csv
import json
import math
from collections import defaultdict
import numpy as np
from lock import check, HERE
from measure import positions, trials, STAGES
from search import P, M, shuffles, inspect, background


def save(name, rows, write=False):
    path = HERE / (name + ".csv")
    if write and not path.exists():
        with path.open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(newline="") as f:
        for i, (row, old) in enumerate(zip(rows, csv.DictReader(f), strict=True)):
            if row.keys() != old.keys():
                raise ValueError(f"{name} column mismatch")
            for key, value in row.items():
                if isinstance(value, float):
                    equal = math.isclose(value, float(old[key]), abs_tol=1e-9, rel_tol=1e-10)
                else:
                    equal = old[key] == ("" if value is None else str(value))
                if not equal:
                    raise ValueError(f"{name} row {i} {key} mismatch")


def summarize(results):
    groups = defaultdict(list)
    for r in results:
        groups[r["condition"], r["bins"], r["input_period"]].append(r)
    rows = []
    for (name, amp, period), seq in groups.items():
        def count(test):
            return sum(int(test(x)) for x in seq)
        rows.append(dict(condition=name, bins=amp, input_period=period, trials=len(seq),
                         picked_exact=count(lambda x: x["period"] == period),
                         picked_double=count(lambda x: x["period"] == 2*period),
                         any_clock=count(lambda x: x["clock"]),
                         exact_clock=count(lambda x: x["period"] == period and x["clock"]),
                         any_shape=count(lambda x: x["shape"]),
                         exact_shape=count(lambda x: x["period"] == period and x["shape"])))
    return rows


def run(write=False, full=True):
    check()
    peaks = positions()
    plain = positions(row_correction=False)
    global_ids = [shuffles(j, False) for j in range(3)]
    local_ids = [shuffles(j, True) for j in range(3)]
    sky, scan = [], []
    for case, data, perms in [("primary", peaks, global_ids), ("no_rows", plain, global_ids),
                              ("local", peaks, local_ids)]:
        off = background(data["control"], perms)
        if case == "primary":
            original_off = off
        result, values = inspect(data[0], perms, off)
        sky.append(dict(method=case, **result))
        for j, stage in enumerate(STAGES):
            for i, p in enumerate(P):
                scan.append(dict(method=case, stage=stage, period=int(p), pairs=int(M[i]),
                                 first=float(values[j, 0, i]), second=float(values[j, 1, i]),
                                 control=float(off[0][j, i]), control_rank=float(off[1][j, i])))
    save("sky", sky, write)
    save("scan", scan, write)
    if write:
        print(json.dumps(sky, indent=2), flush=True)
    if not full:
        return
    results = []
    for trial in range(12):
        for kind, amp, period, x in trials(peaks, trial):
            outcome, _ = inspect(x, global_ids, original_off)
            results.append(dict(trial=trial, condition=kind, bins=amp, input_period=period, **outcome))
        if write:
            print("Completed replay batch", trial + 1, flush=True)
    save("trials", results, write)
    summary = summarize(results)
    save("summary", summary, write)
    if write:
        print((HERE / "summary.csv").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true", help="Write missing outputs. Never overwrite.")
    run(write=parser.parse_args().create)
