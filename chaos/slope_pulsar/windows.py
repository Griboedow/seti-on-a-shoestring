"""Reduce channel 32 windows. Keep the receiver's signed baseband convention."""
import csv
import json
import sys
import numpy as np
from scipy.fft import fft

import archive as arc
from archive import HERE, CHANNEL, PERIOD, FS, HEAD, N, WINDOW, WIDTH, BLOCKS, pin
import gate

STAGES = {"A":(16, 208), "B":(208, 304), "C":(304, 400)}
GATES = (0., .5, .25)
F = np.fft.fftfreq(WINDOW)
BAND = np.flatnonzero(np.tile((abs(F) >= .01) & (abs(F) <= .45), 2))
TEST = np.random.default_rng(5799109).choice(BAND, size=64, replace=False)
FIRST = ["gate_lock.json", "headers.csv", "windows.py", "search.py"]
FROZEN = ["first.json", "A.npz", "A_ranges.csv", "forecast.json"]


def badblocks(raw=False):
    with (HERE/"headers.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == BLOCKS
    bad = set()
    for block, row in enumerate(rows):
        assert tuple(int(row[k]) for k in ("file", "first", "count")) == arc.headjob(block)
        assert int(row["packet"]) == block*16384 and len(row["sha256"]) == 64
        if int(row["received"]) != 16384 or int(row["dropped"]) or float(row["dropblk"]):
            bad.add(block)
    if raw:
        assert set(arc.headers()) == bad
    return bad


def outline(stage):
    lon = gate.check()["longitude"]
    bad = badblocks()
    obs = []
    for spin in range(*STAGES[stage]):
        windows = []
        usable = True
        for g, delay in enumerate(GATES):
            nominal = (spin+lon+delay)*PERIOD*FS-WINDOW/2
            start = round(nominal)
            end = start+WINDOW
            parts = []
            at = start
            while at < end:
                block, within = divmod(at, N)
                assert 0 <= block < BLOCKS
                usable &= block not in bad
                length = min(N-within, end-at)
                file, base, _ = arc.headjob(block)
                first = base+HEAD+WIDTH*(CHANNEL*N+within)
                parts.append((file, first, length*WIDTH))
                at += length
            windows.append((start, start-nominal, parts))
        obs.append((spin, usable, windows))
    return obs


def joblist(obs):
    return [j for spin, usable, win in obs if usable for start, error, jobs in win for j in jobs]


def quality(x):
    # x is time by four signed quadratures, before conversion to floating point.
    dead = np.flatnonzero(np.all(x == 0, axis=1))
    zeros = len(dead) >= 32 and np.any(dead[31:]-dead[:-31] == 31)
    rails = np.count_nonzero((x == -128) | (x == 127))
    return int(zeros), rails


def select(power):
    assert power.shape == (3, 2*WINDOW)
    on, off, blank = power
    ratio = on/np.maximum((off+blank)*.5, 1e-30)
    passing = BAND[ratio[BAND] >= 1.30]
    top = BAND[np.lexsort((BAND, -ratio[BAND]))[:64]]
    tested = np.union1d(passing, top)
    return tested, np.union1d(tested, TEST)


def reduce_stage(stage, fetch=False):
    obs = outline(stage)
    if fetch:
        arc.prefetch(joblist(obs))
    size = len(obs)
    if stage == "A":
        ids = np.arange(WINDOW*2)
    else:
        with np.load(HERE/"A.npz") as a:
            ids = a["ids"]
    fields = np.zeros((len(ids), size, 3), dtype="c8")
    info = np.zeros((size, 3, 4), dtype="i8")
    total = np.zeros((size, 3))
    rows = []
    for i, (spin, use, win) in enumerate(obs):
        for g, (start, error, jobs) in enumerate(win):
            info[i, g, :2] = start, use
            if not use:
                continue
            pieces = []
            for j in jobs:
                b = arc.get(j)
                rows.append(arc.receipt(j, b)+[spin, g])
                pieces.append(b)
            raw = np.frombuffer(b"".join(pieces), dtype="i1").reshape(WINDOW, WIDTH)
            info[i, g, 2:] = quality(raw)
            x = raw.astype("f4").view("c8")
            total[i, g] = np.mean(abs(x)**2, dtype=float)
            y = fft(x, axis=0, norm="ortho")*np.exp(-2j*np.pi*F[:, None]*error)
            fields[:, i, g] = y.T.ravel()[ids]
    arc.ledger(stage+"_ranges.csv", rows, ["spin", "gate"], fetch)
    good = valid(info)
    assert good.any()
    result = dict(total=total, info=info)
    if stage == "A":
        power = (abs(fields[:, good].astype(complex))**2).mean(axis=1).T
        tested, ids = select(power)
        fields = fields[ids]
        result.update(power=power, tested=tested, ids=ids)
    fields[:, ~good] = 0
    return dict(**result, field=fields)


def valid(info):
    return ((info[:, :, 1] == 1) & (info[:, :, 2] == 0)
            & (info[:, :, 3] <= .01*WIDTH*WINDOW)).all(axis=1)


def check_layout(stage, data):
    obs = outline(stage)
    with (HERE/f"{stage}_ranges.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    original = [(int(r["file"]), int(r["first"]), int(r["count"]),
                 int(r["spin"]), int(r["gate"])) for r in rows]
    assert all(len(r["sha256"]) == 64 for r in rows)
    calculated = [(*j, s, g) for s, use, win in obs if use
                  for g, (_, _, jobs) in enumerate(win) for j in jobs]
    assert original == calculated
    np.testing.assert_array_equal(data["info"][:, :, 0], [[w[0] for w in win] for s, use, win in obs])
    np.testing.assert_array_equal(data["info"][:, :, 1],
                                  [[int(use)]*3 for s, use, win in obs])
    mask = valid(data["info"])
    assert np.isfinite(data["field"]).all() and np.isfinite(data["total"]).all()
    assert (data["field"][:, ~mask] == 0).all() and mask.sum() > 0
    if stage == "A":
        tested, ids = select(data["power"])
        assert np.array_equal(tested, data["tested"]) and np.array_equal(ids, data["ids"])
        p = (abs(data["field"][:, mask].astype(complex))**2).mean(axis=1).T
        np.testing.assert_allclose(data["power"][:, ids], p, atol=1e-8)


def record(stage, fetch=False, raw=False):
    pin("first.json", FIRST)
    if stage != "A":
        pin("forecast_lock.json", FROZEN)
    path = HERE/f"{stage}.npz"
    if fetch and not path.exists():
        np.savez_compressed(path, **reduce_stage(stage, True))
    with np.load(path) as a:
        data = dict(a)
    check_layout(stage, data)
    if raw:
        for key, x in reduce_stage(stage).items():
            np.testing.assert_allclose(x, data[key], rtol=2e-6, atol=2e-4)
    return data


def pulse(data):
    all_data = np.vstack([v["total"][valid(v["info"])] for v in data.values()])
    rows = []
    for stage, d in list(data.items())+[("pooled", None)]:
        p = all_data if d is None else d["total"][valid(d["info"])]
        contrast = (p[:, :1]-p[:, 1:])/(p[:, :1]+p[:, 1:])
        mu = contrast.mean(axis=0)
        t = mu*np.sqrt(len(p))/contrast.std(axis=0, ddof=1)
        ok = (mu > 0).all() and ((t > 4).all() if d is None else len(p) >= .9*len(d["info"]))
        rows.append(dict(group=stage, valid=len(p), off_mean=mu[0], blank_mean=mu[1],
                         off_t=t[0], blank_t=t[1], good=int(ok)))
    return rows


if __name__ == "__main__":
    for key in sys.argv[1:]:
        assert key in STAGES
        d = record(key, fetch=True)
        print(key, "retained positions", len(d["field"]), pulse({key:d})[0], flush=True)
