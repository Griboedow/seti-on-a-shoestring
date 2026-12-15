"""Paired sensitivity to a sender and receiver inferring different quartet keys."""

import argparse
import hashlib
import json

import numpy as np
from receiver import METHODS, evaluate
from reduce import rows
from study import HERE, TRIALS, injections, load, measurements, table, threshold

RATES = (0, 0.05, 0.125, 0.25, 0.5)


def run():
    arrays = load()
    original = {
        (r["name"], int(r["trial"])): int(r["passed"])
        for r in rows(HERE / "injections.csv")
        if r["method"] == "pairs"
        and r["duration"] == "full"
        and r["key"] == "linked"
        and float(r["amplitude"]) == 0.5
    }
    names = sorted({k[0] for k in original})
    output = []
    for name in names:
        seed = hashlib.sha256(("key-errors-v1/" + name).encode()).digest()[:8]
        rng = np.random.default_rng(int.from_bytes(seed, "big"))
        a = arrays[name]
        _, d = measurements(a)
        total = np.zeros(len(RATES), dtype=int)
        for trial, offset, amp, kind, e, injected in injections(name, a):
            if amp != 0.5 or kind != "linked":
                continue
            end = offset + 32 * ((len(e) - offset) // 32)
            pos = np.arange(offset + 3, end, 4)
            draws = rng.random(len(pos))
            for i, p in enumerate(RATES):
                changed = injected.copy()
                mistakes = pos[draws < p]
                changed[mistakes] = 2 * d[mistakes] - injected[mistakes]
                result = evaluate(e, changed, "pairs").row
                hit = threshold(result, len(names), METHODS["pairs"][1])
                if p == 0:
                    assert hit == original[name, trial]
                total[i] += hit
        output.extend(
            {"name": name, "error_rate": p, "passed": int(hit), "trials": TRIALS}
            for p, hit in zip(RATES, total)
        )
    summary = [
        {
            "error_rate": p,
            "passed": sum(r["passed"] for r in output if r["error_rate"] == p),
            "trials": len(original),
        }
        for p in RATES
    ]
    return output, summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Save a new table instead of checking the stored one",
    )
    args = parser.parse_args()
    output, summary = run()
    path = HERE / "key-errors.csv"
    totals = HERE / "key-errors.json"
    if args.write:
        table(path, output)
        totals.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    assert [{k: str(v) for k, v in r.items()} for r in output] == rows(path)
    assert summary == json.loads(totals.read_text(encoding="utf-8"))
    print(summary)
