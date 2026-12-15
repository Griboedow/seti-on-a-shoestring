"""Unseen nonbinary restrictions and ordinary controls on real photometry."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import os

for env in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np
import pandas as pd

from model import Exposure, HERE, MIN, TOL, TRACKS, apply, learn
from records import csv, panel, read_visit, lock
from controls import compare

CASES = [(law, ppm) for law in ("memory3", "frame3") for ppm in (1000, 3000, 10000)]
CASES += [(s, 10000) for s in ("frame4", "iid", "persistent", "sine", "changed")]
CASES += [("untouched", 0)]


def select():
    lookups = [{r["TICID"]: r for r in panel("old", stage)
                if r["sample"] == "hosts" and r["crowd"] >= .8 and r["status"] == "ok"}
               for stage in "AB"]
    targets = sorted(lookups[0].keys() & lookups[1].keys(),
                     key=lambda tic: hashlib.sha256(str(tic).encode()).digest())
    return [(lookups[0][i], lookups[1][i]) for i in targets[:24]]


def digits(law, n, stage, rng):
    k = 4 if law == "frame4" else 3
    x = rng.integers(k, size=n)
    if law == "memory3":
        u = rng.integers(2, size=n)
        for t in range(2, n):
            x[t] = (x[t-2]+x[t-1]+u[t]) % 3
    elif law == "persistent":
        idx = np.arange(n)
        idx[rng.random(n) < .8] = 0
        x = x[np.maximum.accumulate(idx)]
    elif law in ("frame3", "frame4", "changed"):
        group = x[:n//3*3].reshape(-1, 3)
        if k == 4:
            group[:, 2] = (group[:, 0]+np.array([2, 0, 3, 1])[group[:, 1]]) % 4
        else:
            group[:, 2] = (group[:, 0]+group[:, 1]+1+stage*int(law == "changed")) % 3
    elif law != "iid":
        raise ValueError(law)
    return x, k


def signal(v, tic, stage, law, ppm):
    p = np.random.default_rng([730114, tic]).uniform(3.8, 8.6)*(1+.003*stage)
    if law == "untouched":
        return v, p
    rng = np.random.default_rng([430911, tic, stage])
    phase = rng.random()
    if law == "sine":
        x = sum(c*np.sinc(j/p)*np.sin(2*np.pi*j*(v.t/p+phase))
                for j, c in enumerate([.55, .30, .15], 1))
    else:
        n = int(np.ceil((v.t[-1]+.5)/p))+3
        z, k = digits(law, n, stage, rng)
        state = [rng.random()]
        for left in (rng.random(n-1) < .41).tolist():
            state.append(.41*state[-1] if left else 1-.59*state[-1])
        values = 2*z/(k-1)-1+.035*(2*np.array(state[::-1])-1)
        edges = p*(np.arange(n+1)-phase)
        area = np.r_[0., np.cumsum(values*np.diff(edges))]

        def at(t):
            j = np.searchsorted(edges, t, side="right")-1
            assert j.min() >= 0 and j.max() < n
            return area[j]+values[j]*(t-edges[j])

        x = at(v.t+.5)-at(v.t-.5)
    y = v.values.copy()
    y[:2] += np.median(y[0])*ppm*1e-6*np.array([[1.], [v.crowd]])*x
    return Exposure(v.cad, v.t, y, v.crowd), p


def trial(pair):
    tic = pair[0]["TICID"]
    original = [read_visit(r) for r in pair]
    out = []
    for case, (law, ppm) in enumerate(CASES):
        (a, pa), (b, pb) = [signal(v, tic, j, law, ppm) for j, v in enumerate(original)]
        chosen = learn(a)
        for track in TRACKS:
            row = dict(TICID=tic, waveform=law, ppm=ppm, track=track, true_a=pa, true_b=pb,
                       crossed=False, correct=False, passed=False, recovered=False)
            out.append(row)
            if track not in chosen:
                continue
            f = chosen[track]
            result, vals = apply(b, f, keep=True)
            row.update(mode=f["mode"], k=f["k"], d=f["d"], duration_a=f["period"],
                       duration_b=result.get("period"), margin_a=f["margin"],
                       margin_b=result.get("margin"), status=result["status"])
            if not (result["passed"] and f["margin"] >= MIN):
                continue
            truth = (law in ("frame3", "frame4", "memory3") and law.startswith(track) and
                     f["mode"] == 0 and f["k"] == int(law[-1]) and f["d"] == 2 and
                     abs(f["period"]/pa-1) <= TOL and abs(result["period"]/pb-1) <= TOL)
            checks = compare(f, vals, np.random.default_rng([3023, tic, case]), result["pdc"])
            row.update(crossed=True, correct=truth, passed=checks["clear"],
                       recovered=truth and checks["clear"], **checks)
    return out


if __name__ == "__main__":
    lock(HERE/"old_lock.json")
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = [r for result in pool.map(trial, select()) for r in result]
    csv("injections.csv", rows)
    d = pd.DataFrame(rows)
    print(d.groupby(["waveform", "ppm", "track"])[["crossed", "correct", "passed", "recovered"]].sum().to_string())
