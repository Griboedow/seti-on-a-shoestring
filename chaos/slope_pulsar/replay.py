"""Additive receiver-bin sensitivity against the strongest other measured competitor."""
import sys
import numpy as np
from search import HERE, FFT, TAU, ORDERS, scan, groups, ranked
from windows import BAND, TEST, WINDOW
sys.path.insert(0, str(HERE.parent/"sector_reference"))
from angles import cycle, fractions

L = 384


def waves(m):
    rng = np.random.default_rng([5799109, m])
    n = np.arange(L)
    k = rng.integers(m, size=(len(TEST), L))
    axis = rng.uniform(-np.pi, np.pi, (len(TEST), 1))
    w = rng.uniform(.1, .45, axis.shape)*rng.choice([-1, 1], size=axis.shape)
    slope = (w+rng.integers(m, size=axis.shape))*TAU/m
    u = fractions(rng.integers(2, size=(len(TEST), L+51)))
    indep = rng.random(k.shape)
    t = n+rng.integers(256, size=axis.shape)
    table = fractions(cycle()[(np.arange(256+51) % 256)])[:256]
    wheel = table[t % 256]
    nonlinear = np.floor(m*table[(t+73) % 256]).astype(int)
    carrier = axis+slope*n
    angle = carrier+TAU*(u+k)/m
    for amp in (2, 4, 8, 16):
        yield "moving", amp, angle, k, w
    yield "stationary", 8, axis+TAU*(u+k)/m, k, np.zeros_like(w)
    yield "independent", 8, carrier+TAU*(indep+k)/m, k, w
    yield "jump", 8, angle+(n >= 288)*np.pi/m, k, w
    yield "common", 8, angle, k, w
    yield "psk", 8, carrier+TAU*(.5+k)/m, k, w
    yield "carrier", 8, carrier, None, w
    yield "fixed_sector", 8, carrier+TAU*u/m, None, w
    yield "counter", 8, carrier+TAU*(wheel+t % m)/m, None, w
    yield "table", 8, carrier+TAU*(wheel+nonlinear)/m, None, w


def rivals(r, ids):
    score, other = np.full(len(TEST), -np.inf), np.full(len(TEST), -1)
    for i in ranked(r, ids)[:2]:
        replace = (other < 0) & (TEST != ids[i])
        score[replace], other[replace] = r["score"][i], ids[i]
    return score, other


def rms(a):
    p = a["power"][1:]
    return np.sqrt(np.array([p[:, BAND[BAND//WINDOW == j]].mean() for j in (0, 1)]))


def plant(background, theta, level, common):
    out, start = [], 0
    for x, good in background:
        y = x.astype(complex)
        stop = start+len(good)
        tone = level[:, None]*np.exp(1j*theta[:, start:stop])
        if common:
            y[:, good] += tone[:, good, None]
        else:
            y[:, good, 0] += tone[:, good]
        out.append((y, good))
        start = stop
    assert start == L
    return out


def agreement(samples, k, m, r):
    # An affine offset in the sector names cancels from each second difference.
    correct, count = np.zeros(len(samples[0][0]), int), 0
    if k is None:
        return correct, count
    start = 0
    h = m-2
    for y, good in samples:
        end = start+len(good)
        if start:
            arg = np.angle(y[:, :, 0])
            axis = r["phi"][:, h, None]
            slope = TAU*r["peak"][:, h, None]/FFT
            label = np.floor((m*arg-axis-slope*np.arange(start, end))/TAU).astype(int) % m
            use = good[:-2] & good[1:-1] & good[2:]
            check = np.diff(label-k[:, start:end], n=2, axis=1) % m == 0
            correct += check[:, use].sum(axis=1)
            count += int(use.sum())
        start = end
    return correct, count


def trial(samples, moving, opponent, m, k, w):
    r = scan(samples, moving)
    best, other = opponent
    won = (r["pick"] > 0) & ((r["score"] > best) |
                             ((r["score"] == best) & (TEST < other)))
    alive = r["ok"].all(axis=1)
    passed = won & alive[np.arange(len(TEST)), r["pick"]-2]
    exact = passed & (r["pick"] == m)
    valid = alive[:, m-2]
    lower = valid & (r["pick"] < m)
    collision = valid & (r["pick"] == m) & ~won
    assert np.array_equal(exact | lower | collision, valid)
    correct, count = agreement(samples, k, m, r)
    err = abs((r["peak"][:, m-2]/FFT-w[:, 0]+.5) % 1-.5)
    return dict(trials=len(TEST), acquired=int(won.sum()), passed=int(passed.sum()),
                harmonic=int((passed & (r["pick"] > m) & (r["pick"] % m == 0)).sum()),
                multiple=int((r["ok"][:, 0].sum(axis=1) > 1).sum()),
                grid=int(valid.sum()), lost_lower=int(lower.sum()), lost_other=int(collision.sum()),
                exact=int(exact.sum()), labels=count*len(TEST), correct=int(correct.sum()),
                exact_labels=count*int(exact.sum()), exact_correct=int(correct[exact].sum()),
                median_rate_error=float(np.median(err)))


def sensitivity(data, stats):
    source = groups(data, TEST, "moving")
    levels = rms(data["A"])[TEST//WINDOW]
    modes = ("moving", "stationary")
    competition = {meth:rivals(stats[meth], data["A"]["tested"]) for meth in modes}
    rows = []
    for m in (2, 4, 8):
        for name, amp, theta, k, w in waves(m):
            samples = plant(source, theta, levels*amp, name == "common")
            for meth in modes:
                values = trial(samples, meth == "moving", competition[meth], m, k, w)
                rows.append(dict(order=m, signal=name, amplitude=amp, receiver=meth, **values))
    return rows
