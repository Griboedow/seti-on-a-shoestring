"""Independently compute both population skewness values and audit saved decisions."""
import csv
from itertools import product
from math import isclose, prod, sqrt
from statistics import median

from experiment_skew import CUT, HERE, check_lock


def population():
    # The mixed tent is linear on two equally probable intervals.
    a = sqrt(3)
    def moment(k):
        return sum(sum(lo**j * hi**(k-j) for j in range(k+1))/(k+1)
                   for lo, hi in ((-a, a/2), (a/2, 0))) / 2

    ell = 1875/128
    p = 1/(2*(1+ell))
    law = ((-sqrt(1+ell), p), (0., 1-2*p), (sqrt(1+ell), p))
    q = m = 0.
    for draw in product(law, repeat=3):
        (u, v, w), weights = zip(*draw, strict=True)
        h = (v + w - (u*u + v*v - 2)/sqrt(ell))/(2*sqrt(2))
        q += prod(weights)*h*h
        m += prod(weights)*h**3
    assert isclose(q, .5) and isclose(moment(2), .5)
    tent, matched = moment(3)/moment(2)**1.5, m/q**1.5
    assert isclose(CUT, (tent+matched)/2, abs_tol=1e-12, rel_tol=0.)
    print("Tent, matched, midpoint", tent, matched, CUT)


def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def audit():
    check_lock()
    rows = read("trials.csv")
    summaries = read("counts.csv")
    assert len(rows) == 1152 and len(summaries) == 6
    assert len({r["star"] for r in rows}) == 6
    assert len({(r["model"], r["rms"]) for r in summaries}) == 6
    for s in summaries:
        data = [r for r in rows if (r["model"], r["rms"]) == (s["model"], s["rms"])]
        assert len(data) == len({(r["star"], r["tile"]) for r in data}) == int(s["trials"]) == 192
        values = [float(r[k]) for r in data for k in ("S1", "S2")]
        assert isclose(median(values), float(s["median_S"]))
        for r in data:
            flags = [int(r[k]) for k in ("on1", "on2", "off1", "off2")]
            assert int(r["shape"]) == int(flags == [1, 1, 0, 0])
            assert int(r["skew"]) == int(float(r["S1"]) > CUT and float(r["S2"]) > CUT)
            assert int(r["old"]) == int(r["pair"])*int(r["shape"])
            assert int(r["new"]) == int(r["old"])*int(r["skew"])
        for k in ("pair", "shape", "skew", "old", "new"):
            assert int(s[k]) == sum(int(r[k]) for r in data)
    print("Verified", len(rows), "trials.")


if __name__ == "__main__":
    population()
    audit()
