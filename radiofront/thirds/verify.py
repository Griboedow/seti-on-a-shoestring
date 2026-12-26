"""Recompute the observed correlations directly, without using search.py."""

import csv
import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


def verify():
    sources = defaultdict(list)
    with gzip.open(HERE / "visits.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            sources[r["star"]].append(r)
    rows = read("scores.csv")
    assert len(rows) == len({r["star"] for r in rows}) == 148
    for row, other in zip(
        rows, np.array(rows, dtype=object).reshape(-1, 2)[:, ::-1].ravel()
    ):
        assert (row["half"], row["pair_id"]) == (other["half"], other["pair_id"])
        data = sources[row["star"]]
        periods = [float(sources[k["star"]][0]["period_d"]) for k in (row, other)]
        errors = [float(sources[k["star"]][0]["error_d"]) for k in (row, other)]
        ts = np.array([float(r["midpoint_s"]) / 86400 for r in data])
        dist = abs(ts[:, None] - ts)
        good = (dist >= 0.2 * max(periods)) & (
            dist <= 0.05 * min(p * p / e for p, e in zip(periods, errors))
        )
        assert np.triu(good, 1).sum() == int(row["pairs"])
        for label in ("I", "V"):
            y = np.array([int(r[label]) for r in data])
            product = np.outer(y - y.mean(), y - y.mean())[good]
            for key, period in zip(["own", "other"], periods):
                for h in (1, 2, 3):
                    a = np.cos(2 * np.pi * h * dist[good] / period)
                    c = (
                        np.corrcoef(a, product)[0, 1]
                        if np.ptp(product) and np.ptp(a)
                        else 0
                    )
                    assert abs(c - float(row[f"{label}_{key}_{h}"])) < 1e-8
    assert [int(r["both"]) for r in read("recovery.csv")] == [0, 59, 58, 0, 0]
    assert all(r["pass"] == "0" for r in read("results.csv"))
    print("Verified 148 stars and all 1,776 observed correlations.")


if __name__ == "__main__":
    verify()
