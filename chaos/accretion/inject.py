"""Conditional sensitivity and counterexamples on measured multiband backgrounds."""
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from archive_rxte import HERE, save
from receiver import N, TAU, learn, scale, validate
from survey import check, data

CASES = [("gated", a) for a in (1, 3, 6)] + [(kind, 6) for kind in ("cycle", "iid", "unframed", "invert")]
SEEDS = (491, 492, 493, 494)


def waveform(i, seed, kind):
    rng = np.random.default_rng([seed, i])
    k = 2+seed % 2
    period = rng.uniform(8, 27)
    angle = TAU*(np.arange(3*N)/period+rng.random())
    shift = rng.integers(2)*.25
    phase = (np.cos(angle+TAU*shift) >= 0).astype(int)
    if kind == "invert":
        phase[N:] = 1-phase[N:]
    if kind == "unframed":
        phase[:] = 0
    digits = rng.integers(k, size=len(angle))
    perturb = rng.random(len(angle)) < .1
    if kind not in ("iid", "cycle"):
        for t in range(2, len(digits)):
            if not perturb[t]:
                digits[t] = (digits[t-1]+digits[t-2]+phase[t]) % k
    mid = np.cos(angle-.37) if kind == "cycle" else 2*digits/(k-1)-1
    signal = np.column_stack((np.cos(angle), mid, np.cos(angle+.04*TAU)))
    return signal.reshape(3, N, 3).transpose(0, 2, 1), period, k


def batch(args):
    idx, star, x = args
    base = np.stack([scale(y) for y in x])
    rows = []
    for seed in SEEDS:
        for model, rms in CASES:
            signal, period, k = waveform(idx, seed, model)
            injected = base+rms*signal
            a, fit = learn(injected[0])
            scores = [a]+[validate(injected[j], j, fit) for j in (1, 2)]
            gates = {key: int(all(r.get(key, 0) for r in scores))
                     for key in ("usable", "clock", "path", "joint")}
            correct = int(bool(fit) and abs(a["period"]/period-1) <= .005 and fit["k"] == k)
            r = dict(star=star, seed=seed, model=model, strength=rms, period=period, k=k,
                     estimate=a.get("period", ""), alphabet=a.get("k", ""), correct=correct,
                     **gates, recovered=gates["joint"]*correct)
            for epoch, v in zip("ABC", scores, strict=True):
                for key in ("clock", "gain"):
                    r[epoch+"_"+key] = v.get(key, "")
            rows.append(r)
    return rows


def totals(rows):
    runs = defaultdict(list)
    for r in rows:
        runs[r["model"], int(r["strength"])].append(r)
    for model, rms in CASES:
        grp = runs[model, rms]
        result = {field: sum(int(r[field]) for r in grp)
                  for field in ("usable", "clock", "path", "joint", "recovered")}
        yield dict(model=model, strength=rms, attempts=len(grp), **result)


if __name__ == "__main__":
    check()
    with ProcessPoolExecutor(4) as pool:
        batches = pool.map(batch, [(i, s, x) for i, (s, x) in enumerate(data())])
        rows = [r for result in batches for r in result]
    save(HERE / "trials.csv", rows)
    summary = list(totals(rows))
    save(HERE / "recovery.csv", summary)
    for r in summary:
        print(r)
