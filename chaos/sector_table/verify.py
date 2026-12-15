"""Independent orbit arithmetic, word counts, quadrature and replay checks."""
from fractions import Fraction as F
from itertools import product
from math import factorial

import numpy as np

from study import (METHODS, N, OFFSETS, all_words, angle, evaluate, harmonic, orbits,
                   records, repeat, reproduce, split)


def elementary_cycles():
    # Build the periodic binary fractions from necklaces, independently of cycle().
    keys = set()
    for n in range(1, 7):
        for bits in product("01", repeat=n):
            word = "".join(bits)
            rotations = {word[j:]+word[:j] for j in range(n)}
            if len(rotations) == n and word == min(rotations) and "0" in word:
                q = F(int(word, 2), 2**n-1)
                keys.add((n, q.numerator, q.denominator))
    table = list(orbits())
    assert len(table) == len(keys)
    for row in table:
        n, a, b = (row[k] for k in ("period", "numerator", "denominator"))
        keys.remove((n, a, b))
        z = np.exp(2j*np.pi*np.array([(a*2**j) % b for j in range(n)])/b)
        np.testing.assert_allclose(z**2, np.roll(z, -1), atol=1e-13)
        for h in (1, 2, 4):
            assert abs(abs((z**h).mean())-float(row["width"])) < 6e-11
        d = (z**2*np.roll(z, 1).conj()).mean()
        e = (z**4*np.roll(z, 2).conj()).mean()
        assert abs(abs(d)-float(row["reverse_one"])) < 6e-11
        assert abs((e*(d.conjugate()/abs(d))**3).real-float(row["reverse_two"])) < 6e-11
    assert not keys


def certify_five():
    # Rational Taylor approximants, |x| <= pi, using pi to 10 decimal places.
    # Uniform complex error < 1e-8, including the argument approximation.
    assert F(22, 7)**21/factorial(21) + F(1, 10**10) < F(1, 10**8)
    def mul(z, w):
        return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]
    def moment(power):
        a = b = F(0)
        for j in range(5):
            r = (power*3*2**j+15) % 31-15
            x = F(31415926536, 10**10)*2*r/31
            for k in range(11):
                a += (-1)**k*x**(2*k)/factorial(2*k)
                if k < 10:
                    b += (-1)**k*x**(2*k+1)/factorial(2*k+1)
        return a/5, b/5
    a, d, e = (moment(j) for j in (1, 3, 15))
    assert sum(x*x for x in a) < F(1, 25)
    assert sum(x*x for x in d) > F(4, 25)
    for _ in range(3):
        e = mul(e, (d[0], -d[1]))
    assert e[0] < -F(1, 100)  # Four-factor product error < 5e-8.


def binary_words():
    words, y = all_words()
    _, fwd, rev = evaluate(y, np.ones(N))
    alternatives = []
    for word in words:
        k = np.array(list(word), dtype=int)
        backwards = k ^ np.array([1, 1, 1, 0, 0, 0])
        def varied(a):
            return np.count_nonzero(a != np.roll(a, 1)) in (2, 4)
        alternatives.append((varied(k), varied(backwards)))
    for method in METHODS:
        f, b = fwd[method], rev[method]
        np.testing.assert_equal(np.array([f["passed"], b["passed"]]).T, alternatives)
        sole = {w for w, a, z in zip(words, f["passed"], b["passed"]) if a and not z}
        assert sole == {"000111", "111000", "010010", "101101"}
        assert (f["passed"] & b["passed"]).sum() == 56
        np.testing.assert_allclose(b["one_1"], .5, atol=1e-11)
        np.testing.assert_allclose(b["two_1"], .5, atol=1e-11)
    assert repeat(y, np.ones(N), split(np.ones(N)))[0].all()


def integration():
    reference = angle(1, 9, "111000", 1)[0]+OFFSETS
    series = harmonic(1, 0)
    np.testing.assert_allclose(np.exp(1j*series[0]), np.exp(1j*reference), atol=1e-12)
    _, forward, reverse = evaluate(series, np.ones(N))
    for method in METHODS:
        assert forward[method]["passed"][0] and not reverse[method]["passed"][0]
    for strength, width in product((0, 1), (.25, 1)):
        low = harmonic(strength, width)
        high = harmonic(strength, width, resolution=512)
        assert np.max(abs(np.angle(np.exp(1j*(high-low))))) < 1e-5
        a, b = evaluate(low, np.ones(N)), evaluate(high, np.ones(N))
        for method in METHODS:
            for j in (1, 2):
                np.testing.assert_equal(a[j][method]["passed"], b[j][method]["passed"])


def repeat_check():
    # For each lag, test all binary assignments. Edge bits have equal multiplicity
    # even after some native samples are dropped. No independence across lags.
    for lag in (1, 2, 3, 4):
        n = 9
        idx = [j for j in range(n-lag) if j not in (2, 5) and j+lag not in (2, 5)]
        patterns = {}
        for word in product((0, 1), repeat=n):
            p = tuple(word[j] ^ word[j+lag] for j in idx)
            patterns[p] = patterns.get(p, 0)+1
        assert len(patterns) == 2**len(idx)
        assert set(patterns.values()) == {2**(n-len(idx))}
    for _, host, w, blank in records():
        # A complete table returns to the same phase at its own period. Confirm
        # directly with the complex band sums, with no phase lift or label fit.
        cut = split(w)
        for lag in (5, 6, 10):
            t = np.arange(cut, N-lag)
            v = np.minimum(w[t], w[t+lag])
            assert v.sum()**2 >= 32*np.dot(v, v)
            phasors = np.exp(1j*host)
            corr = (phasors[:, t+lag]*phasors[:, t].conj()).real @ v/v.sum()
            assert np.min(corr) >= .80
        assert blank.shape == (2, N)


if __name__ == "__main__":
    elementary_cycles()
    certify_five()
    binary_words()
    integration()
    repeat_check()
    reproduce()
    print("Necklaces, rational margins, half-sector relabeling, integration and lag checks passed.")
