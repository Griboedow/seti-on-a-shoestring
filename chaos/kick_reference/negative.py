"""Exact elimination for fixed rotations and conjugations, with or without read 2."""
from fractions import Fraction as F
from itertools import combinations, product
from math import erf, exp, fsum, pi, sin, sqrt
import hashlib
import json

import benchmark as b


def dot(u, v):
    return sum(a*c for a, c in zip(u, v, strict=True))


def remove(v, basis):
    """Project off mutually perpendicular nuisance vectors using rational arithmetic."""
    for u in basis:
        scale = F(dot(v, u), dot(u, u))
        v = tuple(x-scale*y for x, y in zip(v, u, strict=True))
    return v


def sequence(gains, start=0, drive=0, kick=-1):
    x = [start]
    for j, g in enumerate(gains):
        x.append(g*(x[-1] + int(j == kick)) + drive)
    return tuple(x)


def projected(gains, shared, keep):
    candidates = [(1, 1, 1, 1), tuple(range(4)), sequence(gains, start=1)]
    if shared:
        candidates.append(sequence(gains, drive=1))
    basis = []
    for vector in candidates:
        u = remove(tuple(vector[j] for j in keep), basis)
        if any(u):
            basis.append(u)
    choices = [(0,)*len(keep)]
    for p in range(3):
        s = sequence(gains, kick=p)
        v = remove(tuple(s[j] for j in keep), basis)
        choices.extend([v, tuple(-x for x in v)])
    distances = []
    for x, y in combinations(choices, 2):
        delta = tuple((F(t)-r)/2 for t, r in zip(x, y, strict=True))
        distances.append(dot(delta, delta))
    return max(distances)


def check_schedules():
    known = [F(3,10), F(1,6), F(1,4), F(2,7), F(1,6), F(4,5), F(2,7), F(1)]
    w = (2, -3, 0, 1)
    for i, g in enumerate(product((1, -1), repeat=3)):
        v = sequence(g, start=1)
        for p in range(3):
            s = sequence(g, kick=p)
            assert all(abs(2*v[p]*a-c) == 1 for a, c in zip(s, v, strict=True))
        result = [projected(g, shared, keep)
                  for keep in [(0, 1, 2, 3), (0, 1, 3)] for shared in (False, True)]
        assert result == [known[i], 0 if i in (3, 5, 6) else known[i],
                          F(2,7) if i in (0, 3) else 0, F(2,7) if i == 0 else 0]
        if result[2]:
            assert dot(w, v) == 0
            assert max(abs(dot(w, sequence(g, kick=p))) for p in range(3)) == 2
        print("".join("+" if a == 1 else "-" for a in g), *result)
    g = (-2,)*3
    for gain in range(-16, 17):
        x = sequence((gain,)*3, start=1)
        assert dot(w, x) == (gain-1)**2 * (gain+2)
        assert (dot(w, x) == 0) == (gain in (1, -2))
    for keep in [(0, 1, 2, 3), (0, 1, 3)]:
        assert projected(g, True, keep) == F(8,7)
    assert dot(w, sequence(g, start=1)) == dot(w, sequence(g, drive=1)) == 0
    assert [dot(w, sequence(g, kick=p)) for p in range(3)] == [-2, 4, -2]
    for corner in product((-1, 1), repeat=4):
        assert abs(dot(w, corner))*F(3, 5) < 4
    # Equal state-noise variances for every surviving schedule after the erasure.
    for gains in ((1, 1, 1), (1, -1, -1), g):
        response = []
        for t in range(3):
            x = [0]
            for j, gain in enumerate(gains):
                x.append(gain*x[-1] + int(t == j))
            response.append(dot(w, x))
        assert dot(response, response) == 6


def probabilities():
    delta, sigma = pi/32, pi/64
    cap = .5 + .5*erf(delta/(sqrt(2)*sigma))
    for tau in (0., sigma, 4*sigma):
        sd = sqrt(14*sigma*sigma + 6*tau*tau)
        scores = []
        for strength in (1, 2, 4):
            m = strength*delta
            p = b.wrapped_success(m, sd)
            independent = .5 + 2/pi*fsum(sin(k*m)*exp(-.5*k*k*sd*sd)/k
                                          for k in range(1, 402, 2))
            assert abs(independent-p) < 2e-14
            scores.append(p)
        center, edge, negative = scores
        assert negative > edge > center
        if tau == 0:
            assert negative > cap+.005 and negative > edge+.10
            print(f"All-read isometry ceiling {cap:.12f}")
        print(f"Post-update SD / sigma {tau/sigma:.0f}, erased middle rotation {center:.12f}, "
              f"best isometry {edge:.12f}, negative doubler {negative:.12f}")


def run():
    for path, digest in json.loads((b.HERE / "followup.json").read_text()).items():
        payload = (b.HERE / path).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(payload).hexdigest() == digest
    print("Gains, squared norms for all known/shared and erased known/shared")
    check_schedules()
    probabilities()


if __name__ == "__main__":
    run()
