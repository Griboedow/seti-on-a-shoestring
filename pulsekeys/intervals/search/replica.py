"""Use the independently observed neighbor profile as a constant periodic source."""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from masked import N, geometry
from model import contrasts, signed_test
from survey import HERE, decision, split, store, table

INSTRUMENT = HERE.parent / "instrument"


def extract(cache):
    sys.path.insert(0, str(INSTRUMENT))
    from comparison import decode

    with (INSTRUMENT / "comparison.csv").open(newline="", encoding="utf-8") as f:
        r = next(csv.DictReader(f))
    raw = (cache / (r["name"] + ".segment")).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == r["sha256"]
    x, _, _ = decode(r, raw)
    assert x.shape == (460, 1024)
    return x.mean(0, dtype=np.float64)


def waveform(profile, time):
    phase = (time % 1.0) * len(profile) - 0.5
    i = np.floor(phase).astype(int)
    return profile[i % len(profile)] * (1.0 - (phase - i)) + profile[
        (i + 1) % len(profile)
    ] * (phase - i)


def acf(x, lag):
    return float(np.corrcoef(x[:-lag], x[lag:])[0, 1])


def run(profile):
    _, starts, p = geometry()
    q = json.loads((HERE / "masked.json").read_text())["period_s"]
    data = np.genfromtxt(HERE / "masked.csv", names=True, delimiter=",")
    channels = ("pre", "post")
    scale = data["post_prediction"].std()
    noise = [data[k + "_residual"].std() for k in channels]
    t = (
        p
        / q
        * (np.arange(N)[:, None, None] + (starts[:, None] + np.arange(32) + 0.5) / 1024)
    )
    rng = np.random.default_rng(16434505)
    rows = []
    for i, phase in enumerate(rng.random(512)):
        gates = waveform(profile, t + phase).mean(-1)
        diff = gates[:, ::2] - gates[:, 1::2]
        diff *= scale / diff[:, 1].std()
        noisy = diff + rng.normal(size=diff.shape) * noise
        pre, post = noisy.T
        d = contrasts(post)
        test = signed_test(d)
        physical = signed_test(contrasts(pre))
        other = signed_test(contrasts(post, 3, 4))
        first, second = split(d)
        passed = decision(
            test["p"], test["z"], first, second, other["z"], physical["z"], 124
        )
        rows.append(
            {
                "trial": i,
                "phase": phase,
                "z": test["z"],
                "p": test["p"],
                "first": first,
                "second": second,
                "pre_z": physical["z"],
                "other_z": other["z"],
                "acf2": acf(post, 2),
                "acf5": acf(post, 5),
                "passed": passed,
            }
        )
    report = {
        "trials": len(rows),
        "waveform_scale": float(scale),
        "noise_sd": list(map(float, noise)),
        "difference_ms": 1000 * (2 * p - q),
        "difference_bins": 1024 * (2 * p - q) / p,
        "separation_ms": 1000 * 96 * p / 1024,
        "width_ms": 1000 * 32 * p / 1024,
        "nominal": sum(r["p"] <= 0.01 for r in rows),
        "corrected": sum(r["p"] * 124 <= 0.025 for r in rows),
        "passed": sum(r["passed"] for r in rows),
        "median": {
            k: float(np.median([r[k] for r in rows]))
            for k in ("z", "pre_z", "other_z", "acf2", "acf5")
        },
        "observed": {
            k: {str(lag): acf(data[k], lag) for lag in (2, 5)}
            for k in ("pre", "post", "post_prediction", "post_residual")
        },
    }
    return rows, report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache", type=Path, help="Extract the mean shape from the comparison archive"
    )
    args = parser.parse_args()
    path = HERE / "neighbor-mean.npy"
    if args.cache:
        np.save(path, extract(args.cache))
    rows, report = run(np.load(path, allow_pickle=False))
    table(HERE / "replica.csv", rows)
    store(HERE / "replica.json", report)
    print(json.dumps(report, indent=2))
