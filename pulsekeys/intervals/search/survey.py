"""Run the fixed sign-to-gap hypothesis on new and previously inspected windows."""

import csv
import json
from pathlib import Path

import numpy as np
from model import contrasts, groups, signed_test
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
ROOT = HERE.parents[1]
ARCHIVES = {
    "new": DATA / "windows.npz",
    "first": ROOT / "response/windows.npz",
    "long": ROOT / "deep/response/windows.npz",
    "reference": ROOT / "reference/data/windows.npz",
}
ALPHA = 0.025


def read(path):
    with np.load(path, allow_pickle=False) as f:
        return {name: f[name] for name in sorted(f.files)}


def intensities(path):
    return {name: a[:, 2] - a[:, 3] for name, a in read(path).items()}


def controls():
    return {name: a[:, 0] - a[:, 1] for name, a in read(DATA / "controls.npz").items()}


def filtered(d):
    # The first and last two rotations are dropped in each scoring block.
    return d - 0.5 * (np.roll(d, 1, axis=-1) + np.roll(d, -1, axis=-1))


def split(d):
    halfway = len(d) // 2
    return signed_test(d[:halfway])["z"], signed_test(d[halfway:])["z"]


def decision(p, z, first, second, timing, physical, n):
    return int(
        p * n <= ALPHA
        and z * first > 0
        and z * second > 0
        and abs(z) > abs(timing)
        and (physical is None or abs(z) > abs(physical))
    )


def analyze(name, d, pre, cohort, n):
    raw = contrasts(d)
    g = groups(raw)
    test = signed_test(g)
    timing = signed_test(groups(contrasts(d, 3, 4)))
    neigh = signed_test(groups(contrasts(filtered(d))))
    control = signed_test(groups(contrasts(pre))) if pre is not None else {}
    first, second = split(g)
    row = {
        "name": name,
        "sample": cohort,
        "available": len(d),
        "blocks": len(raw),
        "groups": len(g),
        **test,
        "first_z": first,
        "second_z": second,
        "adjusted": min(n * test["p"], 1.0),
        "other_z": timing["z"],
        "other_p": timing["p"],
        "neighbor_z": neigh["z"],
        "neighbor_p": neigh["p"],
        "pre_z": control.get("z"),
        "pre_p": control.get("p"),
        "passed": decision(
            test["p"], test["z"], first, second, timing["z"], control.get("z"), n
        )
        if cohort == "new"
        else None,
    }
    return row


def population(rows, key):
    values = [r[key] for r in rows if r[key] is not None]
    if not values:
        return None
    n = len(values)
    k = sum(v <= 0.01 for v in values)
    return {
        "count": k,
        "sources": n,
        "expected": n * 0.01,
        "tail": float(binom.sf(k - 1, n, 0.01)),
    }


def summarize(rows, original):
    n = len(rows)
    best = min(rows, key=lambda r: r["p"])
    blocks = sum(r["blocks"] for r in rows)
    primary = population(rows, "p")
    return {
        "sources": n,
        "available": sum(r["available"] for r in rows),
        "full_blocks": blocks,
        "covered_rotations": 32 * blocks,
        "scored_rotations": 28 * blocks,
        "strongest": best,
        "threshold": ALPHA if original else None,
        "individual_passes": [r["name"] for r in rows if r["passed"]]
        if original
        else None,
        "population": primary,
        "population_pass": primary["tail"] <= ALPHA if original else None,
        "delay_3_4": population(rows, "other_p"),
        "pre_pulse": population(rows, "pre_p"),
        "neighbor_difference": population(rows, "neighbor_p"),
    }


def table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def store(path, data):
    path.write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def run():
    pre = controls()
    all_names = set()
    fresh, previous = [], []
    summaries = {}
    for cohort, path in ARCHIVES.items():
        data = intensities(path)
        assert not all_names.intersection(data)
        all_names.update(data)
        rows = [
            analyze(name, d, pre.get(name), cohort, len(data))
            for name, d in data.items()
        ]
        if cohort == "new":
            fresh = rows
        else:
            previous.extend(rows)
    summaries["new"] = summarize(fresh, True)
    # The three previous cohorts form one descriptive comparison family.
    for r in previous:
        r["adjusted"] = min(1.0, len(previous) * r["p"])
    summaries["previous"] = summarize(previous, False)
    return fresh, previous, summaries


if __name__ == "__main__":
    fresh, previous, report = run()
    table(HERE / "scores.csv", fresh)
    table(HERE / "previous.csv", previous)
    store(HERE / "summary.json", report)
    print(json.dumps(report, indent=2))
