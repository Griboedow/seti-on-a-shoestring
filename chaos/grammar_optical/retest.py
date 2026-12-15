"""A fresh receiver challenge on 32 different host stars."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd

# Windows workers inherit paths inserted by the other survey modules.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from challenge import digits, select
from weak import learn_weak, test_weak
from model import HERE, TOL, MIN, Exposure, apply, learn
from records import csv, read_visit, panel
from controls import compare

CASES = [(kind, amp) for kind in ("memory3", "memory4", "frame3", "frame4") for amp in (3000, 10000)]
CASES += [(s, 10000) for s in ("changed_memory", "changed", "iid", "persistent", "sine")]
CASES += [("untouched", 0)]


def targets():
    visits = [{r["TICID"]: r for r in panel("old", stage)
               if r["sample"] == "hosts" and r["crowd"] >= .8 and r["status"] == "ok"}
              for stage in "AB"]
    ids = sorted(visits[0].keys() & visits[1].keys(),
                 key=lambda t: hashlib.sha256(str(t).encode()).digest())[24:56]
    assert set(ids).isdisjoint(x["TICID"] for x, _ in select())
    return [(visits[0][i], visits[1][i]) for i in ids]


def alphabet(law, n, stage, rng):
    if law in ("memory4", "changed_memory"):
        k = 4 if law == "memory4" else 3
        perm = np.array([2, 0, 3, 1]) if k == 4 else np.arange(k)
        z = rng.integers(k, size=n)
        u = rng.integers(2, size=n)
        for t in range(2, n):
            z[t] = (z[t-2]+perm[z[t-1]]+u[t]+stage*int(k == 3)) % k
        return z, k
    return digits(law, n, stage, rng)


def add(v, tic, stage, law, ppm):
    p = np.random.default_rng([911331, tic]).uniform(3.8, 8.6)*(1+.003*stage)
    if law == "untouched":
        return v, p
    rng = np.random.default_rng([361905, tic, stage])
    phase = rng.random()
    if law == "sine":
        wave = sum(c*np.sinc(j/p)*np.sin(2*np.pi*j*(v.t/p+phase))
                   for j, c in enumerate([.55, .30, .15], 1))
    else:
        n = int(np.ceil((v.t[-1]+.5)/p))+3
        z, k = alphabet(law, n, stage, rng)
        state = [rng.random()]
        for left in (rng.random(n-1) < .41).tolist():
            state.append(.41*state[-1] if left else 1-.59*state[-1])
        values = 2*z/(k-1)-1+.035*(2*np.array(state[::-1])-1)
        # At most two plateaus intersect a single exposure.
        starts = v.t-.5
        j = np.floor(starts/p+phase).astype(int)
        first = np.clip((j+1-phase)*p-starts, 0, 1)
        wave = first*values[j]+(1-first)*values[j+1]
    y = v.values.copy()
    y[:2] += np.median(y[0])*ppm*1e-6*np.array([[1.], [v.crowd]])*wave
    return Exposure(v.cad, v.t, y, v.crowd), p


def trials(pair):
    tic = pair[0]["TICID"]
    original = [read_visit(r) for r in pair]
    out = []
    for case, (law, ppm) in enumerate(CASES):
        (a, pa), (b, pb) = [add(v, tic, i, law, ppm) for i, v in enumerate(original)]
        chosen = learn(a)
        chosen["weak"] = learn_weak(a)[0]
        for track in ("memory", "frame", "weak"):
            r = dict(TICID=tic, waveform=law, ppm=ppm, track=track, true_a=pa, true_b=pb,
                     crossed=False, passed=False, recovered=False)
            out.append(r)
            f = chosen.get(track)
            if f is None:
                continue
            if track == "weak":
                stats = test_weak(b, f, [87163, tic, case])
            else:
                stats, vals = apply(b, f, keep=True)
                if f["margin"] >= MIN and stats["passed"]:
                    stats.update(compare(f, vals, np.random.default_rng([87163, tic, case]), stats["pdc"]))
            r.update(mode=f["mode"], k=f["k"], d=f["d"], duration_a=f["period"],
                     duration_b=stats.get("period"), margin_a=f["margin"], margin_b=stats.get("margin"),
                     info_a=f.get("info"), info_b=stats.get("info"), status=stats["status"])
            if not (stats["passed"] and f["margin"] >= MIN):
                continue
            correct = (law in ("frame3", "frame4", "memory3", "memory4") and
                       law.startswith(f["track"]) and f["mode"] == 0 and
                       f["k"] == int(law[-1]) and f["d"] == 2 and
                       abs(f["period"]/pa-1) <= TOL and abs(stats["period"]/pb-1) <= TOL)
            r.update(crossed=True, passed=stats["clear"], recovered=correct and stats["clear"],
                     local_ge=stats["local_ge"], fourier_ge=stats["fourier_ge"])
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as pool:
        out = [r for result in pool.map(trials, targets()) for r in result]
    csv("retest.csv", out)
    print(pd.DataFrame(out).groupby(["waveform", "ppm", "track"])[["passed", "recovered"]].sum().unstack().to_string())
