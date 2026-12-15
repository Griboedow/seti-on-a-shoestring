"""Reproduce the scores and audit the algebra, support and missing-read guarantees."""
import csv

import numpy as np

from experiment import D, HERE, nancay, periodic, reproduce
from receiver import evaluate, support


def phasors(a, b):
    np.testing.assert_allclose(np.exp(1j*a), np.exp(1j*b), atol=3e-11, rtol=0)


def identities():
    # Short forward recursion, independent of the analytic signal generator.
    rng = np.random.default_rng(8645)
    m = 144
    c, gamma, alpha, beta = rng.uniform(-.7, .7, 4)
    signs = rng.choice([-1, 1], m//4)
    x = [rng.uniform(-np.pi, np.pi)]
    for j in range(m-1):
        u = D*signs[j//4] if j % 4 == 1 else 0
        x.append((-2*(x[-1]+u)+c+j*gamma) % (2*np.pi))
    y = (np.array(x)+alpha+beta*np.arange(m)) % (2*np.pi)
    t = np.arange(0, m-4, 4)
    e = 2*y[:-1]+y[1:]
    mu = 3*beta+gamma
    phasors(e[t+4]-e[t+3], mu)
    phasors(e[t+3]-e[t], 3*mu)
    r = 2*y[t]-3*y[t+1]+y[t+3]
    phasors(r, 4*D*signs[:-1])
    phasors(r+2*(2*y[t+1]-3*y[t+2]+y[t+4]), 0.)
    # Reconstruct the erased reads from the other slots and a single adjacent pair.
    slope = e[4]-e[3]
    reads = np.arange(0, m, 4)
    symbol = np.sign(np.sin(2*y[reads]-3*y[reads+1]+y[reads+3]))
    restored = -2*(y[reads+1]+D*symbol)+e[0]+slope*(reads+1)
    phasors(restored, y[reads+2])
    phasors(-2*restored+e[0]+slope*(reads+2), y[reads+3])
    for j in range(6):
        wrong = y[t+2]+j*np.pi/3
        phasors(r+2*(2*y[t+1]-3*wrong+y[t+4]), 0.)
    for length, numerator, denominator in ((2, 13, 255), (31, 0x5173A625, (1 << 31)-1)):
        base = periodic(m, numerator, denominator)
        phasors(base[1:], -2*base[:-1])
        phasors(base[4*length:], base[:-4*length])
        # At the start of packet k the preceding displacement is the only one left.
        slopes = base[1::4]-base[::4]
        slopes[1:] += 24*D*signs[:-1]
        phasors(4*(slopes[1+length:]-slopes[1:-length]), 0.)


def orthogonality():
    # Uniform discrete quadrature with no frequency collisions in this finite example.
    modulus, m, lag = 10007, 8, 2
    t = np.array([0, 1, 3, 5, 6, 8, 12, 13])
    freq = np.array([(-3*(16**lag-1)*pow(16, int(j), modulus)) % modulus for j in t])
    assert len(set(freq)) == m and (freq > 0).all()
    phases = 2*np.pi*((np.arange(modulus)[:, None]*freq) % modulus)/modulus
    z = np.exp(1j*(phases+np.arange(m)**2)).mean(axis=1)
    np.testing.assert_allclose(np.mean(abs(z)**2), 1/m, atol=1e-13)


def check_samples():
    for name, q, _, mask, cut in nancay():
        original, scores = evaluate(q, mask, cut)
        assert original["primary"] is not None
        altered, reduced = q.copy(), mask.copy()
        altered[:, 2::4] = np.nan
        reduced[2::4] = False
        without, missing = evaluate(altered, reduced, cut)
        assert without["optional"] is None and without["combined"] is None
        for key in ("basic", "primary", "with_f", "long"):
            np.testing.assert_array_equal(original[key], without[key])
        shifted = q + np.array([.56, -1.72])[:, None]*np.arange(len(mask)) + .62
        _, moved = evaluate(shifted, mask, cut)
        for a, b, d in zip(scores, missing, moved):
            for key, value in a.items():
                if key not in ("curvature", "cancellation"):
                    np.testing.assert_array_equal(value, b[key])
                np.testing.assert_allclose(value, d[key], rtol=0, atol=2e-10)
        for (used, info), (lo, hi) in zip(support(mask, cut), [(0, cut), (cut, len(mask))]):
            t = {j for j in range(0, len(mask)-3, 4) if j >= lo and j+3 < hi
                 and mask[j] and mask[j+1] and mask[j+3]}
            np.testing.assert_array_equal(sorted(t), used["packets"])
            for lag in (1, 2, 31):
                real = sorted(j for j in t if j+4*lag in t)
                np.testing.assert_array_equal(real, used[f"lag{lag}"])
            assert info["core"] and info["long"] and info["optional"]


def incomplete():
    # Each half has forty packets, yet no consecutive pair on the physical clock.
    size = 640
    good = np.ones(size, bool)
    good[4::8] = False
    for starts, info in support(good, size//2):
        assert len(starts["lag1"]) == 0 and not info["core"]
        assert len(starts["packets"]) == 40 and len(starts["lag2"]) == 39
    flags, _ = evaluate(np.zeros((2, size)), good, size//2)
    assert flags["primary"] is None


def benchmarks():
    with (HERE/"trials.csv").open(encoding="utf-8", newline="") as src:
        rows = {(r["record"], r["model"]): r for r in csv.DictReader(src)}
    for host in ("ideal", "all_nrt"):
        assert int(rows[host, "message"]["primary"]) >= (56 if host == "ideal" else 48)
        for model in ("passive", "scheduled", "reset", "table", "minority", "unforced", "unrelated"):
            assert int(rows[host, model]["primary"]) <= 2
        assert int(rows[host, "scheduled"]["basic"]) >= 48
        assert int(rows[host, "alternating"]["long"]) >= 48
        assert int(rows[host, "carrier31"]["primary"]) >= 48
        assert int(rows[host, "carrier31"]["long"]) <= 2
    assert int(rows["loop", "pump"]["primary"]) >= 56


if __name__ == "__main__":
    identities()
    orthogonality()
    check_samples()
    incomplete()
    reproduce()
    benchmarks()
    print("Forward phases, lag moments, missing reads, native times and coverage checked.")
