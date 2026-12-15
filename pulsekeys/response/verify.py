"""Verify retained inputs, independent phase/rank calculations and deterministic replay."""

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from extract import choose_gates
from response import HERE, evaluate, parts, run


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def compare_rows(left, right):
    assert len(left) == len(right)
    for x, y in zip(left, right):
        assert x.keys() == y.keys()
        for k, v in x.items():
            if v != y[k]:
                assert np.isclose(float(v), float(y[k]), rtol=1e-10, atol=1e-12), (k, v, y[k])


def direct(e, d, phase, all_shifts):
    """Build the score from slices and matrix rows, including all full block shifts."""
    m = (len(e) // 32 - 1) * 32
    q = e[phase : phase + m].reshape(-1, 4)
    key = np.sign(q[:, 1] - q[:, 0]) * np.sign(q[:, 3] - q[:, 2])
    if all_shifts:
        seq = np.lib.stride_tricks.sliding_window_view(np.r_[d, d[:-1]], len(d))
    else:
        seq = d[None, :]
    weighted = key * seq[:, phase + 3 : phase + m : 4]
    sums = weighted.reshape(len(weighted), -1, 4, 2).sum(axis=2)
    a, b = sums[:, :, 0], sums[:, :, 1]
    den = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return (a * b).sum(1) / np.where(den > 0, den, 1)


def verify_source(a, row):
    H = int(row["used"]) // 4
    pulse, base, early, late = a[: 4 * H].T
    e, d = pulse - base, early - late
    d -= np.median(d[: 2 * H])
    d = np.clip(d / (1.4826 * np.median(abs(d[: 2 * H]))), -4, 4)
    phase = np.argmax([direct(e[: 2 * H], d[: 2 * H], p, False)[0] for p in range(32)])
    assert int(row["phase"]) == phase
    x, y = [direct(e[k * H : (k + 1) * H], d[k * H : (k + 1) * H], phase, True) for k in (2, 3)]
    means = (x[:, None] + y[None, :]) / 2
    tail = (means >= means[0, 0] - 1e-12).mean()
    assert np.isclose(tail, float(row["shift_p"]), rtol=0, atol=1e-12)
    assert np.isclose(means[0, 0], float(row["score"]), rtol=0, atol=1e-12)


def check_signal():
    """A noiseless response and its sign reversal should both fit the same clock."""
    rng = np.random.default_rng(1284)
    data = rng.standard_normal((1024, 4))
    models, original, _ = parts(data)
    for planted in (0, 7, 31):
        clean = []
        for (index, key), shape in zip(models, original):
            d = np.zeros_like(shape)
            bits = rng.choice([-1, 1], size=(len(key[planted]), 1))
            d[index[planted]] = key[planted] * bits
            clean.append(d)
        for flip in (1, -1):
            result, _ = evaluate(models, [flip * d for d in clean])
            # Rotations within a 32-spin frame can tie in a noiseless example.
            assert result["phase"] % 4 == planted % 4
            assert np.isclose(result["fit"], 1.0)
        assert np.isclose(evaluate(models, [np.zeros_like(d) for d in clean])[0]["shift_p"], 1.0)


def main():
    check_signal()
    checks = {"on": [[480 / 1024, 540 / 1024]], "off": [[552 / 1024, 1 + 450 / 1024]]}
    assert choose_gates(checks) == [(480, 540), (64, 128), (604, 636), (700, 732)]
    catalog = {r["name"]: r for r in table(HERE / "gates.csv")}
    assert not ({"J0835-4510", "J0953+0755"} & set(catalog))
    census = {
        r["name"]: r for r in table(HERE.parent / "data" / "catalog.csv") if r["status"] == "ok"
    }
    assert set(catalog) == set(census)
    for name, row in catalog.items():
        src = census[name]
        assert int(src["rotations"]) == int(row["available"]) and src["utc"] == row["utc"]
        windows = {key: json.loads(src[key]) for key in ("on", "off")}
        try:
            expected = choose_gates(windows)
        except ValueError as exc:
            assert row["status"] == str(exc)
            continue
        actual = [
            (int(row[g + "_start"]), int(row[g + "_stop"]))
            for g in ("pulse", "baseline", "early", "late")
        ]
        assert expected == actual
    rows = table(HERE / "scores.csv")
    with np.load(HERE / "windows.npz", allow_pickle=False) as arrays:
        assert set(arrays.files) == {s for s, c in catalog.items() if c["status"] == "eligible"}
        assert sorted(arrays.files) == [r["name"] for r in rows]
        for r in rows:
            a = arrays[r["name"]]
            g = catalog[r["name"]]
            assert a.shape == (int(g["available"]), 4) and np.isfinite(a).all()
            assert int(g["late_start"]) - int(g["early_start"]) == 96
            assert int(g["pulse_stop"]) + 16 <= int(g["early_start"])
            assert int(g["baseline_stop"]) <= int(g["pulse_start"])
            verify_source(a, r)
        with TemporaryDirectory() as work:
            scratch = Path(work)
            summary = run(arrays, scratch)
            for name in ("scores.csv", "injections.csv"):
                compare_rows(table(HERE / name), table(scratch / name))
            stored = json.loads((HERE / "summary.json").read_text())
            for key in ["population", "earlier_control"]:
                assert np.isclose(summary[key]["statistic"], stored[key]["statistic"])
                del summary[key]["statistic"], stored[key]["statistic"]
            for observed, reference in zip(
                summary["population_injections"], stored["population_injections"]
            ):
                assert np.isclose(observed.pop("median_stat"), reference.pop("median_stat"))
            assert summary == stored
    print("Verified gates, ranks, fitted offsets and injection replay for", len(rows), "sources.")


if __name__ == "__main__":
    main()
