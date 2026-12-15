"""Reproduce the neighbor-weight comparison and the independent synthetic check."""

import argparse
import json
from pathlib import Path

if __package__:
    from . import calibrate as base
else:
    import calibrate as base

import numpy as np

OUTPUT = Path(__file__).with_suffix(".json")
WEIGHTS = (0.0, 0.25, 0.4, 0.5)
FIRST = 2048
LAST = 4095
EXPLORATORY = 512
HEIGHT = 1.5


def filter_signal(x):
    """The detector discards the wrapped end samples before normalization."""
    return x - 0.5 * (np.roll(x, 1, axis=-1) + np.roll(x, -1, axis=-1))


def probabilities(x):
    blocks = base.model.contrasts(x)
    return np.array([base.model.signed_test(row)["p"] for row in blocks])


def compare_weights():
    rng = np.random.default_rng(42)
    data = {}
    for case in ("tails", "white"):
        x = np.stack([base.background(case, i) for i in range(EXPLORATORY)])
        if case == "white":
            for row in x:
                pos, signs = base.model.events(len(row), rng)
                row[pos] += HEIGHT * signs
        neighbors = np.roll(x, 1, axis=-1) + np.roll(x, -1, axis=-1)
        counts = []
        for weight in WEIGHTS:
            y = filter_signal(x) if weight == 0.5 else x - weight * neighbors
            counts.append(int((probabilities(y) <= base.CUTOFFS[0]).sum()))
        data[case] = counts
    return {
        "first_index": 0,
        "last_index": EXPLORATORY - 1,
        "cutoff": base.CUTOFFS[0],
        "weights": list(WEIGHTS),
        "insertion_height": HEIGHT,
        "event_seed": 42,
        "tails": data["tails"],
        "injected_white": data["white"],
    }


def fresh(case):
    paired = []
    for start in range(FIRST, LAST + 1, base.BATCH):
        stop = min(start + base.BATCH, LAST + 1)
        x = np.stack([base.background(case, i) for i in range(start, stop)])
        paired.append(np.column_stack((probabilities(x), probabilities(filter_signal(x)))))
    p = np.concatenate(paired)
    assert p.shape == (LAST - FIRST + 1, 2)
    rows = []
    for cutoff in base.CUTOFFS:
        original, filtered = (p <= cutoff).T
        rows.append(
            {
                "cutoff": cutoff,
                "original": int(original.sum()),
                "filtered": int(filtered.sum()),
                "both": int((original & filtered).sum()),
            }
        )
    return {"case": case, "thresholds": rows}


def simulate():
    comparison = compare_weights()
    assert comparison["tails"] == [19, 42, 15, 5]
    assert comparison["injected_white"] == [423, 371, 314, 239]
    print("Reproduced original comparison", comparison, flush=True)
    rows = [fresh(case) for case in base.CASES if case != "reversed"]
    for row in rows:
        print(row["case"], row["thresholds"])
    return {
        "rotations": base.N,
        "timing": [2, 5],
        "exploration": comparison,
        "fresh": {
            "first_index": FIRST,
            "last_index": LAST,
            "series_per_case": LAST - FIRST + 1,
            "weight": 0.5,
            "rows": rows,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Replay every trial without writing.")
    args = parser.parse_args()
    report = simulate()
    if args.verify:
        assert report == json.loads(OUTPUT.read_text(encoding="utf-8"))
        print("Reproduced every saved count.")
    else:
        OUTPUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
