"""Check the model by direct population enumeration and audit every saved gate."""
from collections import Counter
import csv
from itertools import product
from math import isclose, prod, sqrt

from experiment import HERE, check


def population():
    ell = 1875/128
    p = 1/(2*(1+ell))
    law = ((-sqrt(1+ell), p), (0., 1-2*p), (sqrt(1+ell), p))
    q = c1 = c2 = m = mass = 0.
    for draw in product(law, repeat=5):
        g, weights = zip(*draw, strict=True)
        w = prod(weights)
        y = [(b - (a*a-1)/sqrt(ell))/sqrt(2) for a, b in zip(g, g[1:])]
        a, b, c = [(left+right)/2 for left, right in zip(y, y[1:])]
        mass += w
        q += w*a*a
        c1 += w*a*b
        c2 += w*a*c
        m += w*a*c*(c-a)
    actual = [mass, q, c1/q, c2/q, m/q**1.5]
    expected = [1., .5, .5, 0., 25*sqrt(6)/128]
    assert all(isclose(v, t, abs_tol=1e-12, rel_tol=0.) for v, t in zip(actual, expected, strict=True))
    print("243 population terms", actual)


def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def audit():
    check()
    rows = read("trials.csv")
    pairs = {}
    counts = Counter()
    for r in rows:
        key = r["star"], int(r["tile"]), int(r["rms"])
        assert 0 <= key[1] < 32 and int(r["lag"]) == (8, 16, 32, 64)[key[1] % 4]
        assert key[2] in (1, 2) and r["model"] in ("tent", "matched")
        case = pairs.setdefault(key, {})
        assert r["model"] not in case
        flags = []
        for label in ("on1", "on2", "off1", "off2"):
            q, rho1, rho2, d = (float(r[label+"_"+k]) for k in ("q", "rho1", "rho2", "D"))
            hit = q > .1 and .26 < rho1 < .74 and -.24 < rho2 < .24 and .15 < d < .9
            assert hit == int(r[label+"_passed"])
            flags.append(hit)
        assert int(r["shape"]) == (flags == [True, True, False, False])
        assert int(r["pair"]) in (0, 1)
        assert int(r["both"]) == int(r["shape"])*int(r["pair"])
        case[r["model"]] = int(r["both"])
        for k in ("pair", "shape", "both"):
            counts[r["model"], r["rms"], k] += int(r[k])
    assert len({k[0] for k in pairs}) == 6 and len(pairs) == 384 and len(rows) == 768
    summary = read("counts.csv")
    assert len({(r["model"], r["rms"]) for r in summary}) == 4
    for r in summary:
        assert int(r["trials"]) == 192
        for k in ("pair", "shape", "both"):
            assert int(r[k]) == counts[r["model"], r["rms"], k]
    for amp in (1, 2):
        print("rms", amp, Counter((v["tent"], v["matched"]) for k, v in pairs.items() if k[2] == amp))


if __name__ == "__main__":
    population()
    audit()
