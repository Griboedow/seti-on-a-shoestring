"""Stage locks make the carrier-only pilot and two test periods explicit."""
import csv
import json
import sys
import numpy as np
from archive import HERE, pin, load, measure, tune, TIMES
from decide import score

PLAN = ["protocol.md", "archive.py", "decide.py", "study.py"]
CAL = ["plan.json", "pilot.npz", "pilot_ranges.json", "tuning.json"]
FIRST = ["calibration.json", "early.npz", "early_ranges.json", "early_precision.csv",
         "early_trials.csv", "early_summary.json"]
LAST = ["early_lock.json", "late.npz", "late_ranges.json", "late_precision.csv",
        "late_trials.csv", "late_summary.json"]


def report(stage, results, clock):
    focus = [r for r in results if r["slot_ms"] == 10 and r["mode"] == "fixed"]
    def rate(den, reader):
        return next(v["joint_accuracy"] for v in focus if v["reader"] == reader and v["divisor"] == den)
    u = next(r for r in results if r["mode"] == "uniform" and r["divisor"] == 32
             and r["reader"] == "negative")
    acquisition = min(clock["peak_over_median"]) >= 100
    gain = rate(128, "negative")-rate(128, "passive")
    four = rate(128, "negative")-rate(128, "four_reads")
    return dict(stage=stage, primary=rate(32, "negative"), passive=rate(32, "passive"),
                small=rate(128, "negative"), passive_difference=gain, complete_difference=four,
                acquisition=acquisition, uniform=u["joint_accuracy"])


def save(name, value):
    path = HERE/name
    if not path.exists():
        path.write_bytes((json.dumps(value, indent=2, allow_nan=False)+"\n").encode())
    assert json.loads(path.read_text()) == value


def table(name, rows):
    path = HERE/name
    if not path.exists():
        with path.open("w", newline="") as file:
            output = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
            output.writeheader()
            output.writerows(rows)
    with path.open() as file:
        for x, y in zip(rows, csv.DictReader(file), strict=True):
            assert list(x) == list(y)
            for k, v in x.items():
                if isinstance(v, (float, np.floating)):
                    np.testing.assert_allclose(float(y[k]), v, atol=1e-10, rtol=1e-10)
                else:
                    assert str(v) == y[k]


def run(stage):
    pin("plan.json", PLAN, stage == "pilot")
    if stage == "pilot":
        measure("pilot", online=True)
        setup = tune(load("pilot")["initial"])
        save("tuning.json", setup)
        pin("calibration.json", CAL, True)
        print(stage, setup, flush=True)
        return
    pin("calibration.json", CAL)
    if stage == "late":
        pin("early_lock.json", FIRST)
    setup = json.loads((HERE/"tuning.json").read_text())
    measure(stage, np.array(setup["frequency_hz"]), online=True)
    quality, rows, info = score(stage, load(stage))
    summary = dict(**info, **report(stage, rows, setup))
    summary["coverage"] = summary["acquisition"] and min(info["contrast"]) >= 4
    table(stage+"_precision.csv", quality)
    table(stage+"_trials.csv", rows)
    save(stage+"_summary.json", summary)
    if stage == "early":
        pin("early_lock.json", FIRST, True)
    else:
        pin("late_lock.json", LAST, True)
    print(summary, flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:] or TIMES:
        assert key in TIMES
        run(key)
