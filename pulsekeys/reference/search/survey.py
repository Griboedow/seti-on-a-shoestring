"""Evaluate the frozen pair timing against independent segment phase rotations."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from clock import draws, evidence, standardize
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
PATTERN = np.array([1, -1, -1, 1, -1, 1, 1, -1])
COUNT = 65535
SHORT = 4095
CUTOFF = 40
ALPHA = 0.025
TOL = 1.0e-12


def rng_for(label):
    digest = hashlib.sha256(label.encode("utf-8")).digest()
    return np.random.Generator(np.random.PCG64(int.from_bytes(digest[:8], "big")))


def shifts(label, n):
    return rng_for(label).integers(8, size=(COUNT, n), dtype=np.int8)


def load():
    with np.load(DATA / "windows.npz", allow_pickle=False) as archive:
        return {name: archive[name] for name in sorted(archive.files)}


def table(path, items):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(items[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)


def store(path, item):
    path.write_text(
        json.dumps(item, allow_nan=False, indent=2) + "\n", encoding="utf-8"
    )


def fit(e):
    total = e.sum(0).ravel()
    phase = int(total.argmax())
    half = len(e) // 2
    trace = e.reshape(len(e), 32)[:, phase]
    return {
        "phase": phase,
        "score": float(total[phase]),
        "first": float(trace[:half].sum()),
        "second": float(trace[half:].sum()),
    }


def exceedances(e, permutations, value):
    for start in range(0, len(permutations), 4096):
        group = permutations[start : start + 4096]
        yield int(np.count_nonzero(draws(e, group) >= value - TOL))


def analyze(name, d, n):
    e = standardize(evidence(d, PATTERN))
    control = standardize(evidence(d, PATTERN, 2))
    r, alt = fit(e), fit(control)
    perm = shifts("ref-clock-v1/" + name, len(e))
    initial = 1 + sum(exceedances(e, perm[:SHORT], r["score"]))
    lag_rank = 1 + sum(exceedances(control, perm[:SHORT], alt["score"]))
    rank = initial + sum(exceedances(e, perm[SHORT:], r["score"]))
    p = rank / (COUNT + 1)
    return {
        "name": name,
        "available": len(d),
        "used": len(e) * 128,
        **r,
        "rank": rank,
        "p": p,
        "adjusted": min(1.0, n * p),
        "population_rank": initial,
        "lag_two_phase": alt["phase"],
        "lag_two_score": alt["score"],
        "lag_two_rank": lag_rank,
        "lag_two_p": lag_rank / (SHORT + 1),
        "passed": int(
            n * p <= ALPHA
            and min(r["first"], r["second"]) > 0
            and r["score"] > alt["score"]
        ),
    }


def summarize(rows):
    n = len(rows)

    def population(field):
        k = sum(int(r[field]) <= CUTOFF for r in rows)
        return {
            "count": k,
            "expected": n * CUTOFF / (SHORT + 1),
            "p": float(binom.sf(k - 1, n, CUTOFF / (SHORT + 1))),
        }

    pop = population("population_rank")
    best = min(rows, key=lambda r: r["rank"])
    return {
        "sources": n,
        "available": sum(r["available"] for r in rows),
        "used": sum(r["used"] for r in rows),
        "segments": sum(r["used"] // 128 for r in rows),
        "draws_per_source": COUNT,
        "threshold": ALPHA,
        "largest_passing_rank": int(ALPHA * (COUNT + 1) / n),
        "best": best,
        "individual_passes": [r["name"] for r in rows if r["passed"]],
        "population": pop,
        "population_pass": pop["p"] <= ALPHA,
        "lag_two": population("lag_two_rank"),
    }


def run(arrays):
    scores = []
    for i, (name, a) in enumerate(sorted(arrays.items()), 1):
        scores.append(analyze(name, a[:, 2] - a[:, 3], len(arrays)))
        if not i % 100:
            print("Scored", i, flush=True)
    return scores, summarize(scores)


if __name__ == "__main__":
    records, report = run(load())
    table(HERE / "scores.csv", records)
    store(HERE / "summary.json", report)
    print(json.dumps(report, indent=2))
