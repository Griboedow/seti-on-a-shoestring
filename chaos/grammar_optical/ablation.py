"""Paired, energy-matched tests of the within-level chaotic perturbation."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from spectrum import targets, measure, TESTS
from retest import add, alphabet
from payload import receive, decode
from model import HERE, MIN, TOL, Exposure
from records import csv, lock, read_visit
from weak import learn_weak, test_weak

INPUTS = ["ablation.py", "ablation_plan.md", "payload_lock.json", "payload.csv"]
ARMS = ["tent", "shuffled", "plain"]


def variants(v, tic, stage, wave, ppm):
    p = np.random.default_rng([911331, tic]).uniform(3.8, 8.6)*(1+.003*stage)
    rng = np.random.default_rng([361905, tic, stage])
    phase = rng.random()
    n = int(np.ceil((v.t[-1]+.5)/p))+3
    x, k = alphabet(wave, n, stage, rng)
    state = [rng.random()]
    for left in (rng.random(n-1) < .41).tolist():
        state.append(.41*state[-1] if left else 1-.59*state[-1])
    tent = .035*(2*np.array(state[::-1])-1)
    perm = np.random.default_rng([618709, tic, stage, k]).permutation(tent)
    starts = v.t-.5
    j = np.floor(starts/p+phase).astype(int)
    first = np.clip((j+1-phase)*p-starts, 0, 1)
    result = {}
    for arm, ripple in zip(ARMS, (tent, perm, 0.), strict=True):
        values = 2*x/(k-1)-1+ripple
        intensity = first*values[j]+(1-first)*values[j+1]
        if arm == "tent":
            energy = intensity@intensity
        scale = np.sqrt(energy/(intensity@intensity))
        intensity *= scale
        assert abs((intensity@intensity)/energy-1) < 1.e-12
        y = v.values.copy()
        y[:2] += np.median(y[0])*ppm*1e-6*np.array([[1.], [v.crowd]])*intensity
        result[arm] = (Exposure(v.cad, v.t, y, v.crowd), scale)
    assert np.array_equal(result["tent"][0].values, add(v, tic, stage, wave, ppm)[0].values)
    stop = int(np.floor((v.t[-1]+.5)/p+phase))
    return result, p, phase, decode(x[:stop], k)


def trials(pair):
    tic = pair[0]["TICID"]
    original = [read_visit(r) for r in pair]
    out = []
    for case, (wave, ppm) in enumerate(TESTS):
        if not wave.startswith("memory"):
            continue
        k = int(wave[-1])
        va, pa, _, _ = variants(original[0], tic, 0, wave, ppm)
        vb, pb, phase, source = variants(original[1], tic, 1, wave, ppm)
        assert np.isin(source, (0, 1)).all()
        for arm in ARMS:
            a, scale_a = va[arm]
            b, scale_b = vb[arm]
            row = dict(TICID=tic, waveform=wave, ppm=ppm, arm=arm, scale_a=scale_a, scale_b=scale_b,
                       sent=len(source), accepted=False, acquired=False, correct=0, wrong=0,
                       invalid=0, unobserved=len(source))
            out.append(row)
            f, _ = learn_weak(a)
            if f is None or f["margin"] < MIN:
                continue
            r = test_weak(b, f, [87163, tic, case])
            if not r["clear"] or max(measure(a, f), measure(b, f)) > .45:
                continue
            row["accepted"] = True
            if (f["mode"] != 0 or f["k"] != k or f["d"] != 2 or
                    abs(f["period"]/pa-1) > TOL or abs(r["period"]/pb-1) > TOL):
                continue
            fit, position, bit = receive(b, k)
            origin = int(np.floor(fit["period"]*(.5+fit["phase"])/pb+phase))
            idx = position+origin-2
            keep = (idx >= 0) & (idx < len(source))
            z, u = bit[keep], source[idx[keep]]
            row.update(acquired=True, correct=int((z == u).sum()), wrong=int(((z < 2) & (z != u)).sum()),
                       invalid=int((z >= 2).sum()), unobserved=len(source)-len(z))
    return out


def check(d):
    assert len(d) == 384 and set(d.arm) == set(ARMS)
    keys = ["TICID", "waveform", "ppm"]
    known = pd.read_csv(HERE/"payload.csv").set_index(keys).sort_index()
    for arm in ARMS:
        z = d[d.arm.eq(arm)].set_index(keys).sort_index()
        assert z.sent.equals(known.sent)
        assert z[["correct", "wrong", "invalid", "unobserved"]].sum(axis=1).equals(z.sent)
        assert not (z.acquired & ~z.accepted).any()
        assert (z[["scale_a", "scale_b"]] > 0).all().all()
        if arm == "tent":
            assert z[known.columns].equals(known)
            assert z.scale_a.eq(1).all() and z.scale_b.eq(1).all()
        else:
            print(arm, "acquisitions lost / gained vs tent",
                  (known.acquired & ~z.acquired).sum(), (~known.acquired & z.acquired).sum())
    return d.groupby("arm")[["accepted", "acquired", "sent", "correct", "wrong", "invalid", "unobserved"]].sum()


if __name__ == "__main__":
    lock(HERE/"ablation_lock.json", INPUTS)
    with ProcessPoolExecutor(max_workers=5) as pool:
        results = [r for result in pool.map(trials, targets()) for r in result]
    print(check(pd.DataFrame(results)).to_string())
    csv("ablation.csv", results)
