"""Reproduce the recorded synthetic phase-randomization checks without telescope data."""

import argparse
import hashlib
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
sys.path.insert(0, str(HERE.parent / "search"))
from clock import draws, evidence, standardize

CASES = ("white", "ar85", "bursts", "gain32", "gain37", "fixed32")
N = 1024
TRIALS = 2048
DRAWS = 4095
LIMITS = (40, 204)
LAGS = (1, 2)
PATTERN = np.array([1, -1, -1, 1, -1, 1, 1, -1])


def random_stream(prefix, identifier):
    digest = hashlib.sha256((prefix + identifier).encode()).digest()
    return np.random.Generator(np.random.PCG64(int.from_bytes(digest[:8], "big")))


def background(case, rng):
    x = rng.standard_normal(N)
    if case == "ar85":
        rho = 0.85
        x[1:] *= math.sqrt(1 - rho**2)
        for i in range(1, N):
            x[i] += rho * x[i - 1]
    elif case == "bursts":
        starts = rng.random(N) < 0.006
        mask = np.convolve(starts, np.ones(8, dtype=int))[:N] > 0
        x[mask] *= 10
    elif case in ("gain32", "gain37"):
        phase = rng.uniform(0, 2 * np.pi)
        period = int(case[-2:])
        x *= 1 + 0.8 * np.cos(2 * np.pi * np.arange(N) / period + phase)
    elif case == "fixed32":
        pattern = rng.standard_normal(32)
        pattern -= pattern.mean()
        pattern /= np.sqrt(np.mean(pattern**2))
        x += np.tile(pattern, N // 32)
    else:
        assert case == "white"
    return x


def trial(case, index):
    identifier = f"synthetic/{case}/{index:04d}"
    x = background(case, random_stream("ref-null-v1/", identifier))
    shifts = random_stream("ref-clock-v1/", identifier).integers(8, size=(DRAWS, N // 128))
    ranks = []
    for lag in LAGS:
        e = standardize(evidence(x, PATTERN, lag))
        observed = e.sum(0).max()
        ranks.append(1 + int(np.count_nonzero(draws(e, shifts) >= observed - 1e-12)))
    return ranks


def wilson(k, n):
    z = NormalDist().inv_cdf(0.975)
    center = k + z**2 / 2
    half = z * math.sqrt(k * (1 - k / n) + z**2 / 4)
    return [(center - half) / (n + z**2), (center + half) / (n + z**2)]


def upper_binomial(k, n, p):
    """Inclusive tail, using log probabilities to avoid overflowing n choose i."""
    base = math.lgamma(n + 1)
    logp, logq = math.log(p), math.log1p(-p)
    return min(
        1.0,
        math.fsum(
            math.exp(base - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * logp + (n - i) * logq)
            for i in range(k, n + 1)
        ),
    )


def summarize(ranks):
    assert set(ranks) == set(CASES)
    tests = len(CASES) * len(LAGS) * len(LIMITS)
    rows = []
    for case in CASES:
        values = np.asarray(ranks[case])
        assert values.shape == (TRIALS, len(LAGS)) and np.issubdtype(values.dtype, np.integer)
        assert np.all((values >= 1) & (values <= DRAWS + 1))
        for column, lag in enumerate(LAGS):
            for limit in LIMITS:
                expected = limit / (DRAWS + 1)
                k = int((values[:, column] <= limit).sum())
                p = upper_binomial(k, TRIALS, expected)
                rows.append(
                    {
                        "case": case,
                        "lag": lag,
                        "inclusive_rank_limit": limit,
                        "null_probability": expected,
                        "count": k,
                        "fraction": k / TRIALS,
                        "wilson95": wilson(k, TRIALS),
                        "p_excess": p,
                        "p_adjusted": min(1, tests * p),
                        "excess_flag": tests * p <= 0.05,
                    }
                )
    return {
        "series_per_case": TRIALS,
        "rotations": N,
        "random_draws": DRAWS,
        "tests": tests,
        "excess_flags": sum(r["excess_flag"] for r in rows),
        "rows": rows,
    }


def run():
    ranks = {}
    start = time.monotonic()
    for case in CASES:
        ranks[case] = [trial(case, i) for i in range(TRIALS)]
        print(
            case, TRIALS, "trials. Elapsed seconds", round(time.monotonic() - start, 1), flush=True
        )
    # One row per trial. Each pair is ordered by lag, first 1 and then 2.
    cases = []
    for name, pairs in ranks.items():
        lines = ",\n".join("    " + json.dumps(pair) for pair in pairs)
        cases.append(f'  "{name}": [\n{lines}\n  ]')
    (HERE / "ranks.json").write_text("{\n" + ",\n".join(cases) + "\n}\n", encoding="utf-8")
    (HERE / "calibration.json").write_text(
        json.dumps(summarize(ranks), indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def verify():
    # Separate deterministic edge cases. They are outside the six stochastic samples.
    fixed = np.tile(random_stream("ref-null-v1/", "unit-test").standard_normal(32), N // 32)
    for signal in (fixed, np.zeros(N)):
        for lag in LAGS:
            e = standardize(evidence(signal, PATTERN, lag))
            np.testing.assert_array_equal(e, np.zeros_like(e))
    ranks = json.loads((HERE / "ranks.json").read_text())
    for case in CASES:
        for i in (0, TRIALS - 1):
            assert trial(case, i) == ranks[case][i]
    actual = summarize(ranks)
    saved = json.loads((HERE / "calibration.json").read_text())
    assert actual.keys() == saved.keys()
    for key in actual.keys() - {"rows"}:
        assert actual[key] == saved[key]
    assert len(actual["rows"]) == len(saved["rows"])
    for row, expected in zip(actual["rows"], saved["rows"]):
        assert row.keys() == expected.keys() and row["case"] == expected["case"]
        for key in row.keys() - {"case"}:
            np.testing.assert_allclose(row[key], expected[key], rtol=1e-9, atol=1e-12)
        print(row["case"], row["lag"], row["inclusive_rank_limit"], row["count"], row["p_adjusted"])
    print("Replayed boundary trials and all", actual["tests"], "checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Quick replay from saved ranks.")
    if not parser.parse_args().verify:
        run()
    verify()
