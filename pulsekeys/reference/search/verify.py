"""Direct audits of the measured clock tables and offline numerical replay."""

import argparse
import csv
import json

import numpy as np
from clock import blocks, draws, evidence, inject, standardize
from design import compare
from independent import check_randomizations, direct
from recovery import decode, selected
from recovery import run as recover
from recovery import summarize as recovery_summary
from survey import (
    ALPHA,
    COUNT,
    HERE,
    PATTERN,
    SHORT,
    TOL,
    fit,
    load,
    shifts,
    summarize,
)
from survey import run as survey


def read(path):
    with (HERE / path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def check(actual, reference):
    if isinstance(actual, dict):
        assert actual.keys() == reference.keys()
        for key in actual:
            check(actual[key], reference[key])
    elif isinstance(actual, list):
        assert len(actual) == len(reference)
        for a, b in zip(actual, reference):
            check(a, b)
    elif str(actual) != str(reference):
        assert np.isclose(float(actual), float(reference), rtol=1e-10, atol=1e-12), (
            actual,
            reference,
        )


def load_json(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def tests():
    rng = np.random.default_rng(128499)
    assert np.array_equal(PATTERN, [(-1) ** j.bit_count() for j in range(8)])
    assert all(PATTERN @ np.arange(8) ** power == 0 for power in range(3))
    for k in (1, 2, 4, 8, 16, 32):
        x = np.tile(rng.normal(size=k), 1024 // k)
        for lag in (1, 2):
            assert not evidence(x, PATTERN, lag).any()
            assert not direct(x, lag).any()
    for phase in range(32):
        n = 1024
        idx = phase + 4 * np.arange(31 * 8)
        x = np.zeros(n)
        key = rng.choice([-1, 1], size=len(idx))
        bits = rng.choice([-1, 1], size=31)
        # A small symmetric background gives each segment positive MAD.
        x = rng.uniform(-0.05, 0.05, len(x))
        signal = inject(x, 2.0, phase, key, bits, PATTERN)
        result = decode(signal, idx, key, bits, np.zeros(len(idx)))
        assert result["reference"] == result["words"] == result["local_0"]
        assert result["local_500"] == 0
        # The local key is absent from both acquisition and the product decoder.
        wrong = decode(signal, idx, -key, bits, np.ones(len(idx)))
        assert result["reference"] == wrong["reference"]
        assert not wrong["local_0"]
        assert blocks(signal).shape == (8, 128)
        for lag in (1, 2):
            expected = direct(signal, lag)
            actual = standardize(evidence(signal, PATTERN, lag))
            np.testing.assert_allclose(actual, expected, rtol=0, atol=TOL)
            perms = rng.integers(8, size=(47, 8))
            check_randomizations(expected, perms, draws(actual, perms))


def check_observations(arrays):
    records = read("scores.csv")
    assert [r["name"] for r in records] == sorted(arrays)
    for row in records:
        name = row["name"]
        a = arrays[name]
        d = a[:, 2] - a[:, 3]
        assert (
            int(row["available"]) == len(a) and int(row["used"]) == len(a) // 128 * 128
        )
        perm = shifts("ref-clock-v1/" + name, len(d) // 128)[:SHORT]
        for lag in (1, 2):
            e = direct(d, lag)
            np.testing.assert_allclose(
                standardize(evidence(d, PATTERN, lag)), e, rtol=0, atol=TOL
            )
            s = fit(e)
            scores = draws(e, perm)
            check_randomizations(e, perm[:64], scores[:64])
            rank = 1 + np.count_nonzero(scores >= s["score"] - TOL)
            if lag == 1:
                check(s, {k: row[k] for k in s})
                assert int(row["population_rank"]) == rank
            else:
                assert int(row["lag_two_rank"]) == rank
                check(row["lag_two_score"], s["score"])
                check(row["lag_two_phase"], s["phase"])
        for field in row.keys() - {"name"}:
            row[field] = (
                float(row[field])
                if "." in row[field] or "e" in row[field]
                else int(row[field])
            )
        assert row["p"] == row["rank"] / (COUNT + 1)
        assert row["adjusted"] == min(len(records) * row["p"], 1.0)
        assert row["passed"] == int(
            row["adjusted"] <= ALPHA
            and row["score"] > row["lag_two_score"]
            and min(row["first"], row["second"]) > 0
        )
    check(summarize(records), load_json("summary.json"))
    print(
        "Verified primary and control timing scores and population ranks for",
        len(records),
        "pulsars.",
    )


def check_trials(arrays):
    records = read("injections.csv")
    assert len(records) == 64 * 4 * 4 * 2
    assert {r["name"] for r in records} == set(selected(arrays))
    for r in records:
        for field in r.keys() - {"name", "kind"}:
            r[field] = float(r[field])
        assert 0 <= r["reference"] <= r["words"]
        assert r["acquired_correct"] == (
            r["reference"] if r["planted"] == r["training_phase"] else 0
        )
    check(recovery_summary(records), load_json("recovery.json"))


def audit(full=False):
    if not __debug__:
        raise RuntimeError("Enable assertions for the audit.")
    tests()
    arrays = load()
    check_observations(arrays)
    check_trials(arrays)
    if full:
        check(compare(), load_json("design.json"))
        for run, table, filename in (
            (survey, "scores.csv", "summary.json"),
            (recover, "injections.csv", "recovery.json"),
        ):
            records, report = run(arrays)
            check(records, read(table))
            check(report, load_json(filename))
        print("Replayed full ranks and all injection trials.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    audit(parser.parse_args().full)
