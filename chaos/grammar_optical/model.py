"""Learn distributions on short words and predict a later light curve."""
from pathlib import Path
import sys

import numpy as np
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT/"joint_optical"))
from receiver import BLOCK, Exposure, extract, timing

MODES = (1, 3, 6, 12, 0)
TRACKS = ("memory", "frame")
MIN = .025
TOL = .005


def represent(v, mode):
    if v is None or not len(v.cad) or not v.crowd >= .8:
        return None
    if mode == 0:
        # The timing routine measures span from the first good exposure.
        v = Exposure(v.cad-v.cad[0], v.t, v.values, v.crowd)
        t = timing(v)
        if t is None:
            return None
        y, pos = extract(v, t)
        period = t["period"]
    else:
        span = mode*BLOCK
        start = np.flatnonzero(v.cad % span == 0)
        start = start[start+span <= len(v.cad)]
        start = start[v.cad[start+span-1]-v.cad[start] == span-1]
        pos = v.cad[start]//mode
        y = v.values[:, start[:, None, None]+np.arange(span).reshape(BLOCK, mode)].mean(axis=-1)
        x = np.arange(BLOCK)-(BLOCK-1)/2
        y -= y.mean(axis=-1, keepdims=True)
        y -= ((y*x).sum(axis=-1, keepdims=True)/(x@x))*x
        period = float(mode)
    if len(pos) < 8:
        return None
    return y, pos, period


def uniform(y):
    """Use only the last two axes as a sample, separating channels and replicas."""
    flat = y.reshape(*y.shape[:-2], -1)
    return (rankdata(flat, axis=-1).reshape(y.shape)-.5)/flat.shape[-1]


def words(symbols, k, d):
    n = symbols.shape[-1]-d
    code = symbols[..., :n].astype(np.int32)
    for j in range(1, d+1):
        code *= k
        code += symbols[..., j:j+n]
    return code


def counts(w, size):
    return np.bincount(w.ravel(), minlength=size)


def fit(w, starts, k, d):
    size = k**(d+1)
    table = counts(w, size).reshape(-1, k)
    pairs = table.reshape(-1, k, k).sum(axis=0)+.5
    first = pairs/pairs.sum(axis=1, keepdims=True)
    pooled = table + 8*np.tile(first, (k**(d-1), 1))
    pooled /= pooled.sum(axis=1, keepdims=True)
    phase = (starts[:, None]+np.arange(d, BLOCK)) % (d+1)
    by = counts(w+size*phase, size*(d+1)).reshape(d+1, -1, k)
    frames = by + 8*pooled
    frames /= frames.sum(axis=-1, keepdims=True)
    return np.log2(pooled.ravel()), np.log2(frames.reshape(d+1, -1))


def logref(w, k, d, track):
    """Per-prediction log probabilities for the best in-visit unframed reference."""
    size = k**(2 if track == "memory" else d+1)
    ix = w % size
    c = counts(ix, size).reshape(-1, k)
    return np.log2(np.maximum(1, c)/np.maximum(1, c.sum(axis=1, keepdims=True))).ravel()[ix]


def phase_sums(w, starts, k, d, table):
    """Per-chunk gain sums and sample counts for each possible global end phase."""
    ref = logref(w, k, d, "frame")
    width = d+1
    totals, ns = [], []
    for local in range(width):
        indices = w[:, local::width]
        delta = table[:, indices] - ref[:, local::width]
        totals.append(delta.sum(axis=-1))
        ns.append(indices.shape[1])
    offsets = (np.arange(width)[:, None]-starts[None, :]-d) % width
    scores = np.stack(totals, axis=1)
    return scores[:, offsets, np.arange(len(starts))], np.array(ns)[offsets]


def evaluate(w, starts, k, d, track, table):
    if track == "memory":
        return np.array([np.mean(table[w]-logref(w, k, d, track))])
    s, n = phase_sums(w, starts, k, d, table)
    return s.sum(axis=-1)/n.sum(axis=-1)


def metrics(ws, starts, k, d, track, table, row=None):
    results = [evaluate(w, starts, k, d, track, table) for w in ws]
    if track == "frame":
        if row is None:
            row = int(np.unravel_index(results[0].argmax(), results[0].shape)[0])
        results = [r[row] for r in results]
    else:
        row = 0
    phase = int(results[0].argmax())
    pdc, sap, sky = float(results[0][phase]), float(results[1][phase]), float(results[2].max())
    return dict(pdc=pdc, sap=sap, sky=sky, margin=min(pdc, sap)-max(0., sky),
                phase=phase, row=int(row))


def learn(v):
    best = {}
    for mode in MODES:
        obs = represent(v, mode)
        if obs is None:
            continue
        y, starts, period = obs
        split = len(starts)//2
        learn_u, test_u = uniform(y[0, :split]), uniform(y[:, split:])
        for k in (2, 3, 4):
            for d in (2, 3):
                w = words((k*learn_u).astype(int), k, d)
                ws = words((k*test_u).astype(int), k, d)
                tables = fit(w, starts[:split], k, d)
                for track, table in zip(TRACKS, tables, strict=True):
                    r = metrics(ws, starts[split:], k, d, track, table)
                    if track in best and r["margin"] <= best[track][0]["margin"]:
                        continue
                    config = dict(mode=mode, period=period, k=k, d=d, track=track, chunks=len(starts), **r)
                    best[track] = (config, y[0], starts)
    result = {}
    # Refit with all A chunks. Retain the winning training word-ending residue.
    for track, (r, y, starts) in best.items():
        k, d = r["k"], r["d"]
        w = words((k*uniform(y)).astype(int), k, d)
        pooled, frame = fit(w, starts, k, d)
        table = pooled if track == "memory" else frame[r["row"]]
        result[track] = dict(r, table=table.tolist())
    return result


def apply(v, config, keep=False):
    mode, track, k, d = (config[key] for key in ("mode", "track", "k", "d"))
    obs = represent(v, mode)
    if obs is None:
        return dict(status="coverage", passed=False), None
    y, pos, period = obs
    x = (k*uniform(y)).astype(int)
    ws = words(x, k, d)
    table = np.array(config["table"])
    r = metrics(ws, pos, k, d, track, table if track == "memory" else table[None, :])
    r.pop("row")
    agrees = abs(period/config["period"]-1) <= TOL
    passed = agrees and r["margin"] >= MIN
    r.update(status="usable", period=period, chunks=len(pos), agrees=agrees, passed=passed)
    return r, (x[0], y[0], pos) if keep else None
