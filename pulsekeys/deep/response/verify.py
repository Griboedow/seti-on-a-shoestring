"""Audit observed ranks and paired recovery without network access or raw profiles."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from direct import check
from receiver import METHODS, aligned, all_shifts, evaluate, score
from reduce import from_archive, limits, rows
from study import HERE, load, measurements, run


def compare(actual, expected):
    if isinstance(actual, dict):
        assert actual.keys() == expected.keys()
        for key in actual:
            compare(actual[key], expected[key])
    elif isinstance(actual, list):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected):
            compare(a, b)
    elif str(actual) != str(expected):
        assert np.isclose(float(actual), float(expected), rtol=1e-10, atol=1e-12), (
            actual,
            expected,
        )


def geometry(arrays):
    catalog = {r["name"]: r for r in rows(HERE.parent / "data/catalog.csv")}
    gates = rows(HERE / "gates.csv")
    assert len(catalog) == len(gates) and set(catalog) == {r["name"] for r in gates}
    assert set(arrays) == {r["name"] for r in gates if r["status"] == "ok"}
    for row in gates:
        name = row["name"]
        source = catalog[name]
        assert int(row["available"]) == int(source["rotations"])
        if source["status"] != "ok":
            assert row["reason"] == source["reason"] and name not in arrays
            continue
        try:
            actual = limits(from_archive(source))
        except ValueError as exc:
            assert name not in arrays and row["reason"] == str(exc)
            continue
        assert arrays[name].shape == (int(row["available"]), 4)
        assert np.isfinite(arrays[name]).all()
        assert all(int(row[k]) == value for k, value in actual.items())


def independent_checks(arrays, records):
    for name, a in arrays.items():
        subset = {r["method"]: r for r in records if r["name"] == name}
        check(name, a, subset)
    n = sum(len(a) <= 2560 for a in arrays.values())
    print(
        "Direct scores verified for",
        len(arrays),
        "sources and exhaustive shift pairs for",
        n,
    )


def numerical_tests():
    rng = np.random.default_rng(1284)
    for n in (256, 928, 2048):
        e = rng.integers(-2, 4, n)
        d = np.clip(rng.normal(size=n), -4, 4)
        for method in METHODS:
            for phase in (0, 7, 31):
                idx, key = aligned(e, phase)
                tests = np.unique(np.r_[0, n - 1, rng.integers(n, size=17)])
                expected = score(d[(idx + tests[:, None, None]) % n] * key, method)
                np.testing.assert_allclose(
                    all_shifts(d, idx, key, method)[tests], expected, atol=1e-12
                )
                for blank in (d * 0, np.zeros(n)):
                    assert not all_shifts(blank, idx, key, method).any()
                assert not all_shifts(d, idx, key * 0, method).any()
    # Cross-check the accelerated cosine against all archived source ranks.
    previous = HERE.parents[1] / "response"
    with np.load(previous / "windows.npz", allow_pickle=False) as data:
        for record in rows(previous / "scores.csv"):
            e, d = measurements(data[record["name"]])
            row = evaluate(e, d, "replication").row
            for key, value in row.items():
                compare(value, record[key])
    print("Checked the FFT implementation against the original 191-pulsar search.")


def audit(full=False):
    if not __debug__:
        raise RuntimeError("Enable assertions for the audit.")
    numerical_tests()
    arrays = load()
    geometry(arrays)
    saved = rows(HERE / "scores.csv")
    independent_checks(arrays, saved)
    with TemporaryDirectory() as tmp:
        observed, summary = run(arrays, Path(tmp), simulate=full)
        compare(observed, saved)
        reference = json.loads((HERE / "summary.json").read_text(encoding="utf-8"))
        if full:
            compare(summary, reference)
            compare(rows(HERE / "injections.csv"), rows(Path(tmp) / "injections.csv"))
        else:
            for method in METHODS:
                for key, value in summary[method]["full"].items():
                    compare(value, reference[method]["full"][key])
    print(
        "Checked the two receiver summaries" + (" and all injections." if full else ".")
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true", help="Repeat the signal-recovery simulations too"
    )
    audit(parser.parse_args().full)
