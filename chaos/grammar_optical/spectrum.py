"""Paired weak-rule benchmark with a screen for concentrated oscillations."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from retest import CASES, add
from beta import AMP, FREQ
from model import MIN, TOL, HERE, Exposure, represent, uniform
from weak import learn_weak, test_weak
from records import csv, lock, panel, read_visit

INPUTS = ["confirm_lock.json", "spectrum_plan.md", "spectrum.py", "beta.py", "beta.csv",
          "retest.csv", "nearby_C.csv", "nearby_weak_C.csv", "nearby_C_controls.csv"]
TESTS = [*CASES, ("modes", 10000)]


def targets():
    visits = [{r["TICID"]: r for r in panel("old", stage)
               if r["sample"] == "hosts" and r["crowd"] >= .8 and r["status"] == "ok"}
              for stage in "AB"]
    ids = sorted(visits[0].keys() & visits[1].keys(),
                 key=lambda t: hashlib.sha256(str(t).encode()).digest())[56:88]
    assert len(ids) == 32
    for name in ("injections.csv", "retest.csv"):
        assert not set(ids).intersection(pd.read_csv(HERE/name).TICID)
    return [(visits[0][i], visits[1][i]) for i in ids]


def concentration(x):
    power = (np.abs(np.fft.rfft(x, axis=-1))**2).sum(axis=0)[1:]
    power[:-1] *= 2
    return np.sort(power)[-4:].sum()/power.sum() if power.sum() else 1.


def measure(v, f):
    y = represent(v, f["mode"])[0][0]
    return concentration((f["k"]*uniform(y)).astype(int))


def inject(v, tic, stage, wave, ppm):
    if wave != "modes":
        return add(v, tic, stage, wave, ppm)
    rng = np.random.default_rng([48249, tic, stage])
    phase = rng.uniform(0, 2*np.pi, len(FREQ))
    signal = np.cos(2*np.pi*v.t[:, None]/720*FREQ + phase) @ AMP
    signal /= np.abs(signal).max()
    y = v.values.copy()
    y[:2] += np.median(y[0])*ppm*1e-6*np.array([[1.], [v.crowd]])*signal
    return Exposure(v.cad, v.t, y, v.crowd), np.nan


def trials(pair):
    tic = pair[0]["TICID"]
    original = [read_visit(r) for r in pair]
    for case, (waveform, ppm) in enumerate(TESTS):
        (a, pa), (b, pb) = [inject(v, tic, i, waveform, ppm) for i, v in enumerate(original)]
        f, stats = learn_weak(a)
        r = dict(TICID=tic, waveform=waveform, ppm=ppm, passed=False, recovered=False,
                 retained=False, exact=False, status=stats["status"])
        if f is not None:
            out = test_weak(b, f, [87163, tic, case])
            r.update(status=out["status"], k=f["k"], d=f["d"], mode=f["mode"],
                     margin_a=f["margin"], margin_b=out.get("margin"))
            if f["margin"] >= MIN and out["passed"] and out["clear"]:
                hit = (waveform in ("memory3", "memory4") and f["mode"] == 0 and
                       f["k"] == int(waveform[-1]) and f["d"] == 2 and
                       abs(f["period"]/pa-1) <= TOL and abs(out["period"]/pb-1) <= TOL)
                ca, cb = measure(a, f), measure(b, f)
                keep = max(ca, cb) <= .45
                r.update(passed=True, recovered=hit, retained=keep, exact=keep and hit,
                         concentration_a=ca, concentration_b=cb)
        yield r


def run_trial(pair):
    return list(trials(pair))


if __name__ == "__main__":
    lock(HERE/"spectrum_lock.json", INPUTS)
    with ProcessPoolExecutor(max_workers=5) as pool:
        out = [r for result in pool.map(run_trial, targets()) for r in result]
    csv("spectrum.csv", out)
    print(pd.DataFrame(out).groupby(["waveform", "ppm"])[
        ["passed", "retained", "recovered", "exact"]].sum().to_string())
