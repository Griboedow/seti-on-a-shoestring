"""Reproduce the two geometry controls. Run with --create only in an empty output directory."""
import csv
import os
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

from model import (ANGLES, HERE, N, T, check_moments, field, geometry, lock,
                   metrics, prediction, schedule, supplied)


def random_signs(method, trial, geo, free, original):
    rng = np.random.default_rng([60725, method, trial, geo if method != 1 else 0])
    if method == 1:
        return (1 - 2*rng.integers(0, 2, (N, T), dtype=np.int8))[free]
    if method == 2:
        n = int(free.sum())
        assert n % 2 == 0
        x = np.empty((T, n), dtype=np.int8)
        x[:, :n//2], x[:, n//2:] = 1, -1
    elif method == 3:
        x = original.T.copy()
    else:
        raise ValueError(method)
    rng.permuted(x, axis=1, out=x)
    if trial == 0:
        expected = 0 if method == 2 else original.sum(axis=0)
        assert np.all(x.sum(axis=1) == expected)
    return x.T


def simulate():
    lock()
    models = [geometry(i) for i in range(2)]
    archive, deterministic = supplied(), schedule()
    methods = ["supplied", "focus", "paley", "iid", "balanced", "shuffled"]
    values = {key: np.empty((1 if j < 3 else 64, 2, 3, 2)) for j, key in enumerate(methods)}
    theoretical = {}
    for i, m in enumerate(models):
        free = ~m["fixed"]
        z = archive[free]
        a = m["a"]
        h = field(m, z)
        values["supplied"][0, i] = metrics(h, a)
        perm = np.random.default_rng([60725, 4, i]).permutation(T)
        np.testing.assert_allclose(metrics(h[:, perm], a), values["supplied"][0, i],
                                   atol=1e-12, rtol=0)
        values["focus"][0, i] = metrics(m["focus"][:, None], m["focus"])
        h = field(m, deterministic[free])
        check_moments(m, h)
        values["paley"][0, i] = metrics(h, a)
        theoretical["iid", i] = theoretical["paley", i] = prediction(m)
        theoretical["balanced", i] = prediction(m, np.zeros(1))
        theoretical["shuffled", i] = prediction(m, z.mean(axis=0))
        np.testing.assert_allclose(values["paley"][0, i, :, 0], theoretical["iid", i],
                                   atol=1e-11, rtol=0)
        for method, name in enumerate(methods[3:], 1):
            for trial in range(64):
                x = random_signs(method, trial, i, free, z)
                values[name][trial, i] = metrics(field(m, x), a)
    return [m["meta"] for m in models], values, theoretical


def summarize(values, theoretical):
    summary, checks = [], []
    for name, result in values.items():
        error = abs(result-values["supplied"]).max(axis=(1, 2))
        match = error <= .03
        gaps = result[:, :, 0] - result[:, :, 1:].max(axis=2)
        all_gaps = (gaps > .30).all(axis=(1, 2))
        record = dict(method=name, trials=len(result), match_c=int(match[:, 0].sum()),
                      match_s=int(match[:, 1].sum()), match_both=int(match.all(axis=1).sum()),
                      max_abs_c=error[:, 0].max(), max_abs_s=error[:, 1].max(),
                      gaps_above_30=int(all_gaps.sum()))
        for i, geo in enumerate("AB"):
            record[f"gap_c_{geo}"], record[f"gap_s_{geo}"] = np.median(gaps[:, i], axis=0)
            for j, phi in enumerate(ANGLES):
                analytic = theoretical.get((name, i))
                row = dict(method=name, geometry=geo, angle=phi,
                           analytic_c="" if analytic is None else analytic[j])
                for k, label in enumerate(["c", "s"]):
                    v = result[:, i, j, k]
                    row[label+"_min"] = v.min()
                    row[label+"_median"] = np.median(v)
                    row[label+"_max"] = v.max()
                summary.append(row)
        checks.append(record)
    return summary, checks


def save_or_check(name, rows, create):
    path = HERE / (name + ".csv")
    if create and not path.exists():
        with path.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})
    with path.open(encoding="utf-8", newline="") as stream:
        old = list(csv.DictReader(stream))
    assert len(old) == len(rows)
    for stored, fresh in zip(old, rows):
        assert stored.keys() == fresh.keys()
        for key, value in fresh.items():
            if isinstance(value, str):
                assert stored[key] == value
            else:
                np.testing.assert_allclose(float(stored[key]), value, atol=1e-10, rtol=0)


def run(create=False):
    masks, values, theory = simulate()
    summary, checks = summarize(values, theory)
    for name, rows in [("masks", masks), ("summary", summary), ("checks", checks)]:
        save_or_check(name, rows, create)
    print("Both masks, 10,000-symbol schedules and 64 trials per ensemble reproduced.")


if __name__ == "__main__":
    run("--create" in sys.argv)
