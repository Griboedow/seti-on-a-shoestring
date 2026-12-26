"""Small independent checks of the scores and published counts."""

import argparse
import csv
from unittest.mock import patch

import numpy as np
from scipy.stats import binom

import search
from search import HERE, jumps, signs, wings, words


def rows(filename):
    with (HERE / filename).open() as f:
        return list(csv.DictReader(f))


def explicit(y):
    def score(i):
        d = np.sign(y[i : i + 8 : 2] - y[i + 1 : i + 8 : 2])
        return -(d[0] * d[3] + d[1] * d[2]) / 2

    values = words(y)
    qlen = 8 * (len(y) // 32)
    for (q, offset, unit, shift, j), val in np.ndenumerate(values):
        assert val == score(q * qlen + offset + unit * 24 + 4 * shift + j * 8)


def compare(file, recalculated):
    published = rows(file)
    assert len(published) == len(recalculated)
    for row, expected in zip(recalculated, published):
        assert row.keys() == expected.keys()
        for key, value in row.items():
            if isinstance(value, (float, np.floating)):
                assert np.isclose(value, float(expected[key]), rtol=1e-8, atol=1e-12), (
                    file,
                    key,
                )
            else:
                assert str(value) == expected[key], (file, key)


def check(with_followup):
    rng = np.random.default_rng(7955)
    explicit(rng.integers(-5, 6, 1055))
    for n in (1, 25, 82, 96):
        for k in range(n + 1):
            t = np.r_[np.ones(k), -np.ones(n - k), 0]
            m, count, p = signs(t)
            assert m == n and count == k
            np.testing.assert_allclose(p, binom.sf(k - 1, n, 0.5), rtol=1e-10)
    v = np.ones((4096, 385, 2))
    v[:, 128:192] += 1
    v[:, 192:256] -= 1
    d, s = wings(v)
    assert np.all(d == 128) and np.all(s == 0)
    # Alternating ±45 deg phase, with an orientation reversal between pairs.
    z = np.array([1.0, -1.0, -1.0, 1.0]) * np.pi / 4
    edges = np.broadcast_to(np.diff(z), (1, 2, 3))
    np.testing.assert_allclose(jumps(edges, np.ones((1, 2), bool)), [1])
    profiles = rows("profile.csv")
    assert [int(r["stream_pass"]) for r in profiles] == [0] * 6 + [1] * 4 + [0] * 4
    mirror = rows("mirror.csv")
    assert len({r["source"] for r in mirror}) == len(mirror) == 1049
    assert sum(int(r["passed"]) for r in mirror) == 0
    assert min(mirror, key=lambda r: float(r["p"]))["source"] == "J1404+1159"
    for filename, counts in [
        ("injections.csv", [6, 47, 0, 0]),
        ("vela.csv", [0, 24, 24, 0, 0]),
    ]:
        grouped = {}
        for r in rows(filename):
            group = r["model"], r.get("strength", r.get("degrees"))
            grouped[group] = grouped.get(group, 0) + int(r["passed"])
        assert list(grouped.values()) == counts
    assert [int(r["positive"]) for r in rows("parity.csv")] == [
        59,
        47,
        47,
        47,
        55,
        38,
        46,
        48,
    ]
    assert [int(r["stronger_bins"]) for r in rows("neighbors.csv")] == [0, 6]
    with patch.object(search, "table", compare):
        search.profile()
        search.mirror_search()
        search.polarization()
    if with_followup:
        import followup

        with patch.object(followup, "table", compare):
            followup.audit()
    print("Pulse arithmetic, primary tables and summary checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--with-followup",
        action="store_true",
        help="Also replay FAST, downloading the article if needed",
    )
    check(parser.parse_args().with_followup)
