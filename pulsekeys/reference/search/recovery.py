"""Separate acquisition from known-clock decoding on paired, measured backgrounds."""

import hashlib
import json

import numpy as np
from clock import blocks, evidence, inject, standardize
from survey import (
    ALPHA,
    COUNT,
    HERE,
    PATTERN,
    exceedances,
    fit,
    load,
    rng_for,
    shifts,
    store,
    table,
)

LEVELS = (0.5, 1.0, 1.5, 2.0)
ERRORS = (0.0, 0.125, 0.25, 0.5)
LOCAL = ("local_0", "local_125", "local_250", "local_500")


def selected(arrays):
    def order(name):
        return hashlib.sha256(("ref-recovery-v1/" + name).encode()).digest()

    return sorted(arrays, key=order)[:64]


def template(e, start):
    first = start if start >= 3 else start + 32
    nbits = (len(e) - first) // 32
    pos = first + 4 * np.arange(nbits * 8)
    key = np.where((e[pos - 2] - e[pos - 3]) * (e[pos] - e[pos - 1]) < 0, -1, 1)
    return pos, key


def credits(estimate, truth):
    return float((1 + truth * np.sign(estimate)).sum() / 2)


def decode(signal, pos, key, bits, flips):
    d = blocks(signal).ravel()
    late = pos[::8] >= 128 * (len(d) // 128 // 2)
    truth = bits[late]
    payload = d[pos + 1].reshape(-1, 8)[late] * PATTERN
    reference = d[pos].reshape(-1, 8)[late]
    result = {
        "words": len(truth),
        "reference": credits((reference * payload).sum(1), truth),
    }
    for label, rate in zip(LOCAL, ERRORS):
        signed = (key * np.where(flips < rate, -1, 1)).reshape(-1, 8)[late]
        result[label] = credits((payload * signed).sum(1), truth)
    return result


def detect(x, perm, n):
    raw = evidence(x, PATTERN)
    e = standardize(raw)
    found = fit(e)
    stop = len(raw) // 2
    train = fit(standardize(raw[:stop]))["phase"]
    possible = min(found["first"], found["second"]) > 0
    if possible:
        possible = found["score"] > fit(standardize(evidence(x, PATTERN, 2)))["score"]
    if possible:
        rank = 1
        for above in exceedances(e, perm, found["score"]):
            rank += above
            if rank * n > (COUNT + 1) * ALPHA:
                possible = False
                break
    return found["phase"], train, int(possible)


def source(name, data, n):
    a = data[: len(data) // 128 * 128]
    e, d = a[:, 0] - a[:, 1], a[:, 2] - a[:, 3]
    scale = 1.4826 * np.median(abs(d - np.median(d)))
    rng = rng_for("ref-bits-v1/" + name)
    for trial in range(4):
        phase = int(rng.integers(32))
        pos, key = template(e, phase)
        bits = rng.choice([-1, 1], len(pos) // 8)
        independent = rng.choice([-1, 1], len(pos))
        flips = rng.random(len(pos))
        perm = shifts(f"ref-rank-v1/{name}/{trial}", len(a) // 128)
        for amp in LEVELS:
            linked = inject(d, scale * amp, int(pos[0]), key, bits, PATTERN)
            control = linked.copy()
            control[pos + 1] = d[pos + 1] + scale * amp * key * independent * np.tile(
                PATTERN, len(bits)
            )
            for kind, x in (("linked", linked), ("unrelated", control)):
                best, trained, passed = detect(x, perm, n)
                result = decode(x, pos, key, bits, flips)
                yield {
                    "name": name,
                    "trial": trial,
                    "level": amp,
                    "kind": kind,
                    "planted": phase,
                    "phase": best,
                    "training_phase": trained,
                    "passed": passed,
                    **result,
                    "acquired_correct": result["reference"]
                    if trained == phase
                    else 0.0,
                }


def summarize(records):
    summary = []
    for amp in LEVELS:
        for kind in ("linked", "unrelated"):
            rows = [r for r in records if r["level"] == amp and r["kind"] == kind]
            n = sum(r["words"] for r in rows)
            summary.append(
                {
                    "level": amp,
                    "kind": kind,
                    "trials": len(rows),
                    "clock": sum(int(r["phase"] == r["planted"]) for r in rows),
                    "training_clock": sum(
                        int(r["training_phase"] == r["planted"]) for r in rows
                    ),
                    "passed": sum(r["passed"] for r in rows),
                    "words": n,
                    "words_with_clock": sum(
                        r["words"] for r in rows if r["training_phase"] == r["planted"]
                    ),
                    "accuracy": {
                        k: sum(r[k] for r in rows) / n
                        for k in ("reference", *LOCAL, "acquired_correct")
                    },
                }
            )
    return summary


def run(arrays):
    records = []
    for j, name in enumerate(selected(arrays), 1):
        records.extend(source(name, arrays[name], len(arrays)))
        if not j % 16:
            print("Paired trials on", j, "pulsars", flush=True)
    return records, summarize(records)


if __name__ == "__main__":
    records, report = run(load())
    table(HERE / "injections.csv", records)
    store(HERE / "recovery.json", report)
    print(json.dumps(report, indent=2))
