"""Held-out moving-path simulation. Receiver gates only, no sky attribution cuts."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import pandas as pd
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from survey import local
from detector import D, likelihood, rotate, analyze, configuration, split
from simulate import HERE, scene, observe, LEVELS, TARGETS

CASES = [(kind, a) for kind in ("chaos", "iid") for a in LEVELS]
CASES += [(kind, .4) for kind in ("steady", "sine", "timer")]+[("absent", 0.)]
STAGES = ["fit", "near", "far"]


def mismatches(u, s, w, offset):
    segments = split(u.real, w, offset)
    signs = segments.sum(axis=1) > 0
    positions = D[-1]+offset+np.arange(len(signs))*w+w//2
    count = int((signs != (s["bits"][positions] > 0)).sum())
    return min(count, len(signs)-count), len(signs)


def run_case(models, case, amplitude):
    cfg = None
    clock = passed = rate = True
    missed, total, raw_errors, known_errors, known_n = 0, 0, 0, 0, 0
    s0 = models[0]
    for j, s in enumerate(models):
        x = observe(s, amplitude, case)
        r = analyze(x, cfg)
        corrected = rotate(x, r)
        unconstrained = likelihood(corrected)
        if cfg is None:
            cfg = configuration(r)
        rate &= r["delay"] == s["delay"] and abs(r["hz"]-s["hz"]) < .1
        clock &= unconstrained["width"] == s["width"]
        passed &= local(r, cfg[3]) and unconstrained["width"] == cfg[3]
        if j != 0 and case in ("chaos", "iid"):
            e, n = mismatches(corrected, s, cfg[3], r["origin"])
            missed += e
            total += n
            truth = (s["offset"]-D[-1]) % s["width"]
            old = rotate(x, r, correct=False)
            k, _ = mismatches(old, s, s["width"], truth)
            clean, count = mismatches(corrected, s, s["width"], truth)
            raw_errors += k
            known_errors += clean
            known_n += count
    recovered = bool(passed and rate and clock)
    return dict(case=case, amplitude=amplitude, lag=s0["delay"], width=s0["width"], hz=s0["hz"],
                selected_lag=cfg[0], selected_width=cfg[3], tracked=rate, duration=clock, gate=passed,
                recovered=recovered, errors=missed if recovered else 0, bits=total if recovered else 0,
                fixed_errors=raw_errors if recovered else 0, tracked_errors=known_errors if recovered else 0,
                known_bits=known_n if recovered else 0)


def trial(key):
    name, i = key
    models = [scene(name, i, stage) for stage in STAGES]
    assert len({m["hz"] for m in models}) == len({m["delay"] for m in models}) == 1
    assert all(not np.array_equal(models[0]["bits"], m["bits"]) for m in models[1:])
    return [dict(name=name, trial=i, **run_case(models, kind, a)) for kind, a in CASES]


def totals(df):
    return df.groupby(["case", "amplitude"], sort=False, as_index=False).agg(
        trials=("trial", "size"), tracked=("tracked", "sum"), same_width=("duration", "sum"),
        gate=("gate", "sum"), recovered=("recovered", "sum"), errors=("errors", "sum"),
        bits=("bits", "sum"), fixed_errors=("fixed_errors", "sum"),
        tracked_errors=("tracked_errors", "sum"), known_bits=("known_bits", "sum"))


def run():
    from capture import write
    jobs = [(name, i) for i in range(24, 48) for name in TARGETS]
    data = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for i, group in enumerate(pool.map(trial, jobs)):
            data.extend(group)
            if (i+1) % 24 == 0:
                print(i+1, len(jobs), flush=True)
    table = pd.DataFrame(data)
    write("trials.csv", table)
    result = totals(table)
    write("sensitivity.csv", result)
    print(result.to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
