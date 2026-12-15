"""Control signals on the same recorded backgrounds. No real data used to choose cutoffs."""
from collections import defaultdict
import hashlib

import numpy as np

from inputs import HERE, CACHE, read, save, schedule
from receiver import N, TOL, combine, discover, later
from search import locked

CASES = [("coded", a) for a in (1, 2, 4)]
CASES += [(s, 4) for s in ("uncoded", "independent", "periodic", "both", "shift")]


def parameters(g, tile):
    rng = np.random.default_rng([221577, g, tile])
    return (rng.uniform(6.4, 15.6), int(rng.integers(5, 10)), int(rng.integers(2)),
            rng.uniform(.35, .65))


def integrate(y, period, start):
    boundary = np.arange(N+1)/period + start
    i = boundary.astype(int)
    area = np.r_[0., y.cumsum()][i] + (boundary-i)*y[i]
    return np.diff(area)*period


def signal(params, seed, kind, shift=False):
    period, width, bit, p = params
    if shift:
        period *= 1.01
    rng = np.random.default_rng(seed)
    n = 400
    phase = rng.random()
    if kind == "periodic":
        t = 2*np.pi*((np.arange(N)+.5)/period+phase)
        return np.sqrt(2)*np.sin(t)*np.sinc(1/period)
    frame = int(rng.integers(width))
    bits = rng.integers(0, 2, (n//width+2, width))
    if kind != "uncoded":
        bits[:, -1] = bit ^ np.bitwise_xor.reduce(bits[:, :-1], axis=1)
    signs = 2*bits.ravel()[frame:frame+n]-1
    u = rng.random(n)
    if kind != "independent":
        for i in range(n-2, -1, -1):
            u[i] = p*u[i+1] if u[i] < p else 1-(1-p)*u[i+1]
    return integrate(signs*(.2+.8*u)/np.sqrt((1+.2+.04)/3), period, phase)


def evaluate(x, g, tile, kind, rms):
    params = parameters(g, tile)
    p, w, bit, _ = params
    y = x.copy()
    for i in range(6):
        if i%2 and kind != "both":
            continue
        for j in range(4):
            seed = [6413, g, tile, i, j]
            y[i, j] += rms*signal(params, seed, kind, kind == "shift" and i >= 2)
    model, score = discover(y[:2])
    scores = [score]+[later(y[i:i+2], model) if model else None for i in (2, 4)]
    result = combine(scores)
    location = int(result["usable"] and all(abs(s["period"]/p-1) <= TOL for s in scores))
    correct = int(bool(model) and model["width"] == w and model["bit"] == bit)
    return dict(group=g, tile=tile, model=kind, rms=rms, period=p, width=w, bit=bit,
                **result, location=location, rule=correct,
                recovered=result["joint"]*location*correct)


def totals(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r["model"], int(r["rms"])].append(r)
    for kind, amp in CASES:
        group = groups[kind, amp]
        yield dict(model=kind, rms=amp, attempted=len(group),
                   **{k: sum(int(r[k]) for r in group) for k in
                      ("usable", "clock", "law", "code", "joint", "location", "rule", "recovered")})


def run():
    locked()
    rows = schedule()
    hashes = {r["key"]: r["sha256"] for r in read(HERE/"reductions.csv")}
    trials = []
    for g in range(28):
        values = []
        for r in rows[g*6:g*6+6]:
            x = np.load(CACHE/(r["key"]+"_tiles.npz"), allow_pickle=False)["x"]
            if hashlib.sha256(x.tobytes()).hexdigest() != hashes[r["key"]]:
                raise ValueError("Changed reduction")
            values.append(x)
        block = np.stack(values)
        for j in range(4):
            tile = (7*g+8*j)%32
            for kind, amp in CASES:
                trials.append(evaluate(block[:, tile], g, tile, kind, amp))
    out = list(totals(trials))
    save(HERE/"trials.csv", trials)
    save(HERE/"recovery.csv", out)
    for r in out:
        print(r)


if __name__ == "__main__":
    run()
