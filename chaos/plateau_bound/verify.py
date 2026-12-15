"""Offline checks with forward torus dynamics, an independent SVD and exact arithmetic."""
from fractions import Fraction as F
import json
import math
import numpy as np
from bounds import (HERE, INV, LOSS, SCALE, Z, caps, gap, gaussian, passive,
                    pin, projection, serialized)


def constants():
    def atan_bounds(x):
        y = F(0)
        for i in range(25):
            y += (-1)**i * x**(2*i+1) / (2*i+1)
            if i == 23:
                lo = y
        return lo, y

    # Machin's formula and the alternating arctan series.
    a, b = atan_bounds(F(1, 5))
    c, d = atan_bounds(F(1, 239))
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    assert 2*pi_hi*INV**2 < SCALE**2 < 2*pi_lo*(INV+1)**2
    assert F(45, 100)*64 > 9*pi_hi
    assert sum(F(1, math.factorial(i)) for i in range(6)) > F(27, 10)
    assert 6*4096*F(2, 5)*F(10, 27)**40 / 9 < F(LOSS, SCALE)
    for r in range(4):
        w = sum(F(1, 4)**i for i in range(4) if (r-i) % 4 != 2)
        assert w / (1-F(1, 256)) == F([324, 336, 84, 276][r], 255)


def paths():
    # Turns, including two distinct command timings and arbitrary nuisance shifts.
    d, drive = F(1, 64), F(5, 23)
    a, b, e = F(-3, 5), F(4, 17), F(11, 12)
    for n in (1, 2, 10, 44, 45):
        last = 4*n-1
        for k in {0, n//2, n-1}:
            for u in range(4*k, 4*k+4):
                for v in range(4*k, 4*k+4):
                    x = F(9, 17)
                    y = (x + d*(Z**u + Z**v - 2*e*Z**last)) % 1
                    for j in range(last+1):
                        if j % 4 != 2:
                            h = sum(Z**(t-j) for t in (u, v) if j <= t)
                            actual = (y-x-2*d*(a+b*j)) % 1
                            assert actual == (d*(h-2*(a+b*j+e*Z**(last-j)))) % 1
                        common = d if j//4 != k and j % 4 == 1 else 0
                        x = (-2*(x+common+d*(j == u))+drive) % 1
                        y = (-2*(y+common-d*(j == v))+drive) % 1


def dense(n):
    tick = np.array([4*k+r for k in range(n) for r in (0, 1, 3)])
    lag = np.arange(4*n)[:, None] - tick
    h = np.where(lag >= 0, (-.5)**np.maximum(0, lag), 0.)
    design = np.column_stack([np.ones(len(tick)), tick, h[-1]])
    for width, predicted in zip((2, 3), projection(n)):
        x = design[:, :width]
        assert np.linalg.matrix_rank(x) == (2 if n == 1 else width)
        residual = h - (h @ np.linalg.pinv(x).T) @ x.T
        norms = (residual**2).sum(axis=1)
        np.testing.assert_allclose(norms, np.array(predicted, float), rtol=0, atol=2e-13)
    # All sixteen ordered pairs of sign timings per packet.
    r = residual.reshape(n, 4, -1)
    pairs = ((r[:, :, None, :] + r[:, None, :, :]) / 2)**2
    np.testing.assert_allclose(pairs.sum(axis=-1).max(axis=(1, 2)),
                               norms.reshape(n, 4).max(axis=1), atol=1e-14)
    assert predicted[-1] == 0
    if n == 1:
        assert predicted == [F(2, 7), F(8, 7), F(2, 7), 0]
    return norms.reshape(n, 4)


def check():
    for file in ("design.json", "model.json", "results_lock.json"):
        pin(file)
    constants()
    paths()
    stored = (HERE / "bounds.json").read_bytes().replace(b"\r\n", b"\n")
    assert stored == serialized()
    first = json.loads(stored)["first"]
    assert first == dict(slot0=34, slot1=44, slot2=2, slot3=1,
                         clock_slot1=45, packet_choice=45, common_slot=44, future=48)
    for n in range(1, 49):
        p, scores, winners = caps(n)
        expected = [(1,)] * n
        if n >= 10:
            expected[-1] = (0,)
        assert winners == expected
        assert scores["common_slot"] == scores["slot1"]
        norms = dense(n)
        for i in range(4):
            reference = sum(.5*math.erfc(-math.sqrt(2*x)) for x in norms[:, i]) / n
            assert abs(reference - scores[f"slot{i}"][0]/SCALE) < 1e-13
        for key, upper in scores.items():
            lo, hi = gap(p, upper)
            assert hi-lo < 100
            assert (lo > 0) if n >= first[key] else (hi < 0)
        if n == 44:
            lo, hi = gap(p, scores["slot1"])
            assert 22238236 * 10**7 < lo <= hi < 22238237 * 10**7
        if n == 45:
            lo, hi = gap(p, scores["packet_choice"])
            assert 71749593 * 10**8 < lo <= hi < 71749594 * 10**8
    assert all(passive(n)[0] > gaussian(F(448, 85))[1] for n in range(48, 96))
    print("Verified 4,704 slot projections, 18,816 timing pairs and the 44/45/48 certificates.")


if __name__ == "__main__":
    check()
