"""Packet continuity, scheduled rotations and matched Nançay phase-background replays."""
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from receiver import evaluate, support, visibility


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gap_clock"))
import signals as gen

TRIALS = 64
D = np.pi/32


def lock(create=False):
    inputs = ["protocol.md", "experiment.py", "receiver.py", "../gap_clock/signals.py",
              "../gap_clock/pump.npz", "../repeat_sky/linear.npz", "../bright_grid/selection.json"]
    hashes = {}
    for path in inputs:
        content = (HERE / path).read_bytes()
        if not path.endswith(".npz"):
            content = content.replace(b"\r\n", b"\n")
        hashes[path] = hashlib.sha256(content).hexdigest()
    path = HERE / "plan.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(hashes, indent=2, sort_keys=True)+"\n").encode())
    assert hashes == json.loads(path.read_text())


def periodic(n, num, den):
    # Rotate an exact rational state instead of expanding a floating approximation.
    turns = np.array([num*pow(-2, j, den) % den for j in range(n)])
    return turns*(2*np.pi/den)


def passive(signs, n, steered):
    k = np.arange(signs.shape[1]+1)
    rates = (2*np.pi/31)*(k*k % 31) if steered else np.zeros(len(k))
    increments = np.broadcast_to(np.repeat(rates[:-1], 4), (len(signs), signs.size//len(signs)*4)).copy()
    increments[:, ::4] -= 2*D*signs
    increments[:, 3::4] = -rates[1:]/2
    return np.column_stack((np.zeros(len(signs)), increments[:, :n-1].cumsum(axis=1)))


def models(n, key):
    rng = np.random.default_rng([31047, key])
    bits = 2*rng.integers(2, size=(TRIALS, gen.N//4))-1
    free = np.stack([gen.digits(rng)[:n] for _ in range(TRIALS)])
    def force(b):
        return np.stack([gen.forced(row, 4)[:n] for row in b])
    moves = force(bits)
    common = free + moves
    yield "message", common[:, None]
    other = 2*rng.integers(2, size=bits.shape)-1
    yield "unrelated", np.stack((common, free+force(other)), axis=1)
    rare = np.where(rng.random(bits.shape) < .95, 1, -1)
    yield "minority", (free+force(rare))[:, None]
    yield "unforced", free[:, None]
    yield "passive", passive(bits, n, False)[:, None]
    yield "scheduled", passive(bits, n, True)[:, None]
    start = rng.uniform(-np.pi, np.pi, (TRIALS, (n+3)//4, 1))
    packets = start * np.array([1., -2., 4., -8.])
    packets += D*bits[:, :packets.shape[1], None]*np.array([0., 0., -2., 4.])
    yield "reset", packets.reshape(TRIALS, -1)[:, None, :n]
    yield "table", np.resize(gen.table(4), n)[None, None]
    alt = 1 - 2*(np.arange(gen.N//4) % 2)
    yield "alternating", (free + gen.forced(alt, 4)[:n])[:, None]
    for name, a, b in [("carrier2", 13, 255), ("carrier31", 0x5173A625, (1 << 31)-1)]:
        yield name, (periodic(n, a, b)+moves)[:, None]


def pump():
    with np.load(HERE.parent / "gap_clock" / "pump.npz", allow_pickle=False) as archive:
        z = archive["states"]
    assert (np.hypot(z[:, 0], z[:, 1]) >= .1).all()
    return np.arctan2(-z[:, 1], z[:, 0])


def nancay():
    cuts = json.loads((HERE.parent / "bright_grid" / "selection.json").read_text())
    with np.load(HERE.parent / "repeat_sky" / "linear.npz", allow_pickle=False) as f:
        for name in ("B1", "B2", "B3"):
            x, off = np.stack([f[f"{name}_{j}"] for j in (0, 1)], axis=1)
            assert x.shape == off.shape == (2, 1875)
            yield name, np.angle(x), np.angle(off), visibility(x, off), cuts[name]["cut"]


def run():
    coverage, trials, scores = [], [], []
    replay = pump()
    joint = {}

    def expose(name, mask, cut):
        for half, (_, info) in zip(("early", "late"), support(mask, cut)):
            coverage.append(dict(record=name, half=half, cut=cut, **info))

    def report(name, model, n, passed):
        trials.append(dict(record=name, model=model, trials=n,
                           **{k: "" if v is None else int(v.sum()) for k, v in passed.items()}))

    def check(name, model, q, good, cut):
        passed, stats = evaluate(q, good, cut)
        n = len(q) if q.ndim == 3 else 1
        report(name, model, n, passed)
        for half, value in zip(("early", "late"), stats):
            scores.append(dict(record=name, model=model, half=half, **{
                k: "" if not np.isfinite(v).all() else f"{np.median(v):.10f}"
                for k, v in value.items()}))
        if name.startswith("B"):
            if model not in joint:
                joint[model] = (n, passed.copy())
            else:
                count, previous = joint[model]
                assert n == count
                for k, arr in passed.items():
                    if arr is None or previous[k] is None:
                        previous[k] = None
                    else:
                        previous[k] &= arr

    def observed(x, host, seed, noisy, count):
        rng = np.random.default_rng([31048, seed])
        a, b = rng.uniform(-np.pi, np.pi, size=(2, count, 2, 1))
        drift = a+b*np.arange(host.shape[-1])
        if noisy:
            drift += rng.normal(0, np.pi/64, size=drift.shape)
        return np.angle(np.exp(1j*(host + x + drift)))

    for j, (name, n) in enumerate([("ideal", 2048), ("loop", len(replay))]):
        mask, host = np.ones(n, dtype=bool), np.zeros((2, n))
        expose(name, mask, n//2)
        batch = models(n, 0) if not j else [("pump", replay[None, None])]
        for model, x in batch:
            check(name, model, observed(x, host, j, True, TRIALS), mask, n//2)
    for j, (name, host, off, good, cut) in enumerate(nancay(), 2):
        expose(name, good, cut)
        check(name, "sky", host, good, cut)
        check(name, "blank", off, good, cut)
        for model, x in models(host.shape[-1], j):
            count = 1 if model == "table" else TRIALS
            check(name, model, observed(x, host, j, False, count), good, cut)
        x = replay[None, None, :host.shape[-1]]
        check(name, "pump", observed(x, host, j, False, 1), good, cut)
    for model, (count, passed) in joint.items():
        report("all_nrt", model, count, passed)
    return coverage, trials, scores


def save(name, rows, create):
    path = HERE / (name+".csv")
    if create and not path.exists():
        with path.open("x", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="utf-8", newline="") as inp:
        old = list(csv.DictReader(inp))
    assert len(old) == len(rows)
    for actual, saved in zip(rows, old):
        assert actual.keys() == saved.keys()
        for k, v in actual.items():
            if name == "scores" and k not in ("record", "model", "half") and v != "":
                assert abs(float(v)-float(saved[k])) <= 2e-9
            else:
                assert str(v) == saved[k]


def reproduce(create=False):
    lock()
    for name, rows in zip(("coverage", "trials", "scores"), run()):
        save(name, rows, create)
    print("Both bands, time splits, all alternatives and the unmodified sky reproduced.")


if __name__ == "__main__":
    if "--lock" in sys.argv:
        lock(True)
    else:
        reproduce("--create" in sys.argv)
