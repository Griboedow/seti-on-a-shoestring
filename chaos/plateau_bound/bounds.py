"""Finite-record Gaussian ceilings. Every comparison uses integer enclosures."""
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = 10**20
INV = 39894228040143267793  # floor(SCALE / sqrt(2 pi)), checked independently
LOSS = SCALE // 10**14
Z = F(-1, 2)


def pin(name):
    for path, digest in json.loads((HERE / name).read_bytes()).items():
        data = (HERE / path).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(data).hexdigest() == digest, path


@lru_cache(None)
def gaussian(q):
    """Enclose Phi(sqrt(q)) in units 1/SCALE. Bound terms before summing."""
    assert 0 <= q <= 6
    if not q:
        return (SCALE // 2,) * 2
    a, b = q.numerator, q.denominator
    lo = math.isqrt(a * SCALE**2 // b)
    hi = lo + 1
    lower = upper = 0
    # Integral of exp(-x^2/2). Consecutive terms have ratio at most q/6.
    for i in range(41):
        if i % 2:
            lower -= hi
            upper -= lo
        else:
            if i < 40:  # stop the lower series after negative term 39
                lower += lo
            upper += hi
        mult, div = a * (2*i+1), b * 2 * (i+1) * (2*i+3)
        lo = lo * mult // div
        hi = (hi * mult + div - 1) // div
    assert 0 < lower <= upper
    return (SCALE//2 + lower*INV//SCALE,
            SCALE//2 + (upper*(INV+1) + SCALE-1)//SCALE)


def mean(intervals):
    total = len(intervals)
    return (sum(x for x, _ in intervals)//total,
            (sum(y for _, y in intervals) + total-1)//total)


def passive(n):
    """Conservative guarantee for the original receiver, with a 1e-14 charge."""
    groups = [[0]] + [[4*k+1, 4*k+3, 4*k+4] for k in range(n-1)]
    groups.append([4*n-3, 4*n-1])
    times = [F(sum(g), len(g)) for g in groups]
    ss = sum((x-t)**2 for g, t in zip(groups, times) for x in g)
    v = [F(1, len(groups[k])) + F(1, len(groups[k+1]))
         + (times[k+1]-times[k])**2 / ss for k in range(n)]
    return tuple(u-LOSS for u in mean([gaussian(4/x) for x in v]))


def projection(n):
    """Squared norms of h_t after removal of clock, then clock and terminal mode."""
    grid = [j for j in range(4*n) if j % 4 != 2]
    m = len(grid)
    center = F(sum(grid), m)
    ss = sum((j-center)**2 for j in grid)
    total = trend = norm = F(0)
    stats = []
    for t in range(4*n):
        seen = int(t % 4 != 2)
        total = Z*total + seen
        trend = Z*trend + (t-center)*seen
        norm = Z**2*norm + seen
        stats.append((total, trend, norm, norm-total**2/m-trend**2/ss))
    a, b, _, terminal = stats[-1]
    assert (terminal == 0) == (n == 1)
    clock, full = [], []
    for t, (u, v, w, left) in enumerate(stats):
        cross = Z**(grid[-1]-t)*w - u*a/m - v*b/ss
        assert terminal or not cross
        clock.append(left)
        full.append(left - (cross**2/terminal if terminal else 0))
        assert 0 <= full[-1] <= left <= F(112, 85)
    return clock, full


def caps(n):
    clock, full = projection(n)
    rows = [full[j:j+4] for j in range(0, 4*n, 4)]
    winners = [tuple(i for i, x in enumerate(r) if x == max(r)) for r in rows]

    def ceiling(values):
        return mean([gaussian(4*x) for x in values])

    scores = {f"slot{i}": ceiling(full[i::4]) for i in range(4)}
    scores["clock_slot1"] = ceiling(clock[1::4])
    scores["packet_choice"] = ceiling([max(r) for r in rows])
    scores["common_slot"] = tuple(max(x) for x in zip(*(scores[f"slot{i}"] for i in range(4))))
    scores["future"] = gaussian(F(448, 85))
    return passive(n), scores, winners


def gap(achievable, upper):
    return achievable[0]-upper[1], achievable[1]-upper[0]


def report():
    rows = [caps(n) for n in range(1, 49)]
    first = {}
    for key in rows[0][1]:
        margins = [gap(p, u[key]) for p, u, _ in rows]
        assert all(lo > 0 or hi < 0 for lo, hi in margins)
        first[key] = next((i+1 for i, (lo, _) in enumerate(margins) if lo > 0), None)
    exceptions = {}
    for n, (_, _, winners) in enumerate(rows, 1):
        for k, win in enumerate(winners):
            if win != (1,):
                exceptions.setdefault(f"packet N-{n-k}, slots {list(win)}", []).append(n)
    selected = {}
    for n in (1, 9, 10, 43, 44, 45, 47, 48):
        p, u, _ = rows[n-1]
        selected[n] = dict(passive=p, **u)
    return dict(scale=SCALE, first=first, exceptions=exceptions, intervals=selected)


def serialized():
    return (json.dumps(report(), indent=2) + "\n").encode()


if __name__ == "__main__":
    pin("design.json")
    data = serialized()
    target = HERE / "bounds.json"
    if not target.exists():
        target.write_bytes(data)
    assert target.read_bytes().replace(b"\r\n", b"\n") == data
    print(json.loads(data)["first"])
