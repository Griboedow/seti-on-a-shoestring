"""Reproduce the synthetic interval-detector null checks, with no telescope data."""

import argparse
import hashlib
import inspect
import json
import math
import os
import sys
import time
from pathlib import Path
from statistics import NormalDist

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent / "search"
sys.path.insert(0, str(SEARCH))
sys.dont_write_bytecode = True
import model

assert Path(model.__file__).resolve() == SEARCH / "model.py"
CASES = ("white", "ar85", "period3", "bursts", "tails", "reversed")
TIMINGS = ((2, 5), (3, 4))
CUTOFFS = (0.01, 0.025 / 127)
N = 640
TRIALS = 2048
BATCH = 128


def background(case, index):
    if case == "reversed":
        return background("tails", index)[::-1]
    label = f"interval-null-v1/{case}/{index:04d}"
    seed = int.from_bytes(hashlib.sha256(label.encode()).digest()[:8], "big")
    rng = np.random.Generator(np.random.PCG64(seed))
    x = rng.standard_normal(N)
    if case == "ar85":
        rho = 0.85
        x[1:] *= math.sqrt(1 - rho**2)
        for i in range(1, N):
            x[i] += rho * x[i - 1]
    elif case == "period3":
        phase = int(rng.integers(3))
        profile = np.array([-1.0, -0.25, 1.25])
        profile /= np.sqrt(np.mean(profile**2))
        x += profile[(np.arange(N) + phase) % 3]
    elif case == "bursts":
        impulses = rng.random(N) < 0.006
        active = np.convolve(impulses, np.ones(8, dtype=int))[:N] > 0
        x[active] *= 10
    elif case == "tails":
        tail = 8.0 * (rng.random(N + 64) < 0.02)
        decay = math.exp(-1 / 3)
        for i in range(1, len(tail)):
            tail[i] += decay * tail[i - 1]
        x += tail[64:]
    else:
        assert case == "white"
    return x


def scores(x):
    out = np.empty((len(x), len(TIMINGS), 2))
    for column, (short, long) in enumerate(TIMINGS):
        d = model.contrasts(x, short=short, long=long)
        assert d.shape == (len(x), N // 32)
        for i, vector in enumerate(d):
            test = model.signed_test(vector)
            out[i, column] = test["p"], test["z"]
    return out


def simulate():
    result = np.empty((len(CASES), TRIALS, len(TIMINGS), 2))
    start = time.monotonic()
    for row, case in enumerate(CASES):
        for lo in range(0, TRIALS, BATCH):
            hi = min(lo + BATCH, TRIALS)
            x = np.stack([background(case, i) for i in range(lo, hi)])
            result[row, lo:hi] = scores(x)
        print(
            case, TRIALS, "series. Elapsed seconds", round(time.monotonic() - start, 1), flush=True
        )
    return result


def wilson(k, n):
    z = NormalDist().inv_cdf(0.975)
    center = k + z**2 / 2
    half = z * math.sqrt(k * (1 - k / n) + z**2 / 4)
    return [(center - half) / (n + z**2), (center + half) / (n + z**2)]


def upper_binomial(k, n, p):
    if not k:
        return 1.0
    base = math.lgamma(n + 1)
    logp, logq = math.log(p), math.log1p(-p)
    return min(
        1.0,
        math.fsum(
            math.exp(base - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * logp + (n - i) * logq)
            for i in range(k, n + 1)
        ),
    )


def attainable_rates():
    """Exact ideal reference for 20 independent fair signs and untied ranks 1 to 20."""
    counts = np.array([1], dtype=np.int64)
    for rank in range(1, N // 32 + 1):
        counts = np.pad(counts, (rank, 0)) + np.pad(counts, (0, rank))
    one_sided = np.cumsum(counts) / counts.sum()
    two_sided = np.minimum(1.0, 2 * np.minimum(one_sided, one_sided[::-1]))
    return [
        {
            "cutoff": bound,
            "ideal_hit_rate": float(counts[two_sided <= bound].sum() / counts.sum()),
            "ideal_expected_count": float(TRIALS * counts[two_sided <= bound].sum() / counts.sum()),
        }
        for bound in CUTOFFS
    ]


def summarize(series):
    assert series.shape == (len(CASES), TRIALS, len(TIMINGS), 2)
    assert np.isfinite(series).all() and np.all((series[..., 0] > 0) & (series[..., 0] <= 1))
    tests = (len(CASES) - 1) * len(TIMINGS) * len(CUTOFFS)
    rows = []
    for case, values in zip(CASES, series):
        for col, (short, long) in enumerate(TIMINGS):
            p, z = values[:, col].T
            results = []
            for bound in CUTOFFS:
                count = int((p <= bound).sum())
                row = {
                    "cutoff": bound,
                    "count": count,
                    "fraction": count / TRIALS,
                    "wilson95": wilson(count, TRIALS),
                }
                if case != "reversed":
                    excess = upper_binomial(count, TRIALS, bound)
                    row.update(
                        p_excess=excess,
                        p_adjusted=min(1.0, tests * excess),
                        excess_flag=tests * excess <= 0.05,
                    )
                results.append(row)
            rows.append(
                {
                    "case": case,
                    "timing": f"{short}/{long}",
                    "positive_z": int((z > 0).sum()),
                    "negative_z": int((z < 0).sum()),
                    "zero_z": int((z == 0).sum()),
                    "mean_z": float(z.mean()),
                    "thresholds": results,
                }
            )
    forward, backward = series[-2:]
    return {
        "rotations": N,
        "series_per_case": TRIALS,
        "independent_series": TRIALS * (len(CASES) - 1),
        "amplitude": float(inspect.signature(model.contrasts).parameters["amp"].default),
        "untied_reference": attainable_rates(),
        "comparisons": tests,
        "excess_flags": sum(v.get("excess_flag", False) for r in rows for v in r["thresholds"]),
        "reversal_checks": {
            "pairs_across_both_timings": TRIALS * len(TIMINGS),
            "different_p": int((forward[..., 0] != backward[..., 0]).sum()),
            "z_not_opposite_to_1e_12": int((abs(forward[..., 1] + backward[..., 1]) > 1e-12).sum()),
        },
        "rows": rows,
    }


def check_equal(fresh, stored):
    if isinstance(stored, dict):
        assert fresh.keys() == stored.keys()
        for key in stored:
            check_equal(fresh[key], stored[key])
    elif isinstance(stored, list):
        assert len(fresh) == len(stored)
        for a, b in zip(fresh, stored):
            check_equal(a, b)
    elif isinstance(stored, float):
        assert math.isclose(fresh, stored, rel_tol=1e-9, abs_tol=1e-12)
    else:
        assert fresh == stored


def run():
    series = simulate()
    report = summarize(series)
    np.savez_compressed(
        HERE / "ranks.npz", cases=CASES, timings=TIMINGS, p=series[..., 0], z=series[..., 1]
    )
    (HERE / "calibration.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def verify():
    with np.load(HERE / "ranks.npz", allow_pickle=False) as data:
        assert data["cases"].tolist() == list(CASES)
        np.testing.assert_array_equal(data["timings"], TIMINGS)
        series = np.stack((data["p"], data["z"]), axis=-1)
    selected = [0, TRIALS // 2, TRIALS - 1]
    for row, case in enumerate(CASES):
        x = np.stack([background(case, i) for i in selected])
        np.testing.assert_allclose(scores(x), series[row, selected], atol=1e-12, rtol=0)
    report = summarize(series)
    check_equal(report, json.loads((HERE / "calibration.json").read_text()))
    for row in report["rows"]:
        print(
            row["case"],
            row["timing"],
            row["mean_z"],
            [(r["count"], r.get("p_adjusted")) for r in row["thresholds"]],
        )
    print("Paired time reversals", report["reversal_checks"])
    print("Replayed selected trials and all", report["comparisons"], "planned comparisons.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Quick replay from archived p and z.")
    if not parser.parse_args().verify:
        run()
    verify()
