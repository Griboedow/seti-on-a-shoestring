"""Evaluate late crossings against transition-preserving and spectral controls."""
from concurrent.futures import ProcessPoolExecutor
import os
import sys

for env in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np
import pandas as pd

from model import HERE, MIN, evaluate, words, phase_sums, apply, uniform
from detector import surrogates
from markov import sample
from records import bank, csv, lock, panel, read_visit


def compare(f, values, rng, real):
    x, y, pos = values
    k, d, track = f["k"], f["d"], f["track"]
    table = np.array(f["table"])

    def gain(symbols):
        w = words(symbols, k, d)
        tab = table if track == "memory" else table[None, :]
        return np.array([evaluate(z, pos, k, d, track, tab).max() for z in w])

    np.testing.assert_allclose(gain(x[None, :]), real, atol=1e-10)
    if track == "memory":
        randomized = gain(sample(x, k, 199, rng))
    else:
        s, n = phase_sums(words(x, k, d), pos, k, d, table[None, :])
        offset = rng.integers(d+1, size=(199, 1, len(pos)))
        shifts = (offset+np.arange(d+1)[None, :, None]) % (d+1)
        ix = np.arange(len(pos))
        randomized = (s[0, shifts, ix].sum(axis=-1)/n[shifts, ix].sum(axis=-1)).max(axis=1)
    simulated, errors = surrogates(y, rng, 99)
    spec = gain((k*uniform(simulated)).astype(int))
    return dict(local_ge=int((randomized >= real-1e-12).sum()), local_max=float(randomized.max()),
                fourier_ge=int((spec >= real-1e-12).sum()), fourier_max=float(spec.max()),
                spectral_error=float(np.median(errors)),
                clear=bool(max(randomized.max(), spec.max()) < real-1e-12))


def work(task):
    r, f, stage = task
    out, vals = apply(read_visit(r), f, keep=True)
    assert out["passed"]
    rng = np.random.default_rng([8027, r["TICID"], r["sector"], int(f["track"] == "frame")])
    result = compare(f, vals, rng, out["pdc"])
    return dict(TICID=r["TICID"], sector=r["sector"], track=f["track"], stage=stage,
                pdc=out["pdc"], **result)


def passes(group, stage):
    a = pd.read_csv(HERE/f"{group}_A.csv")
    b = pd.read_csv(HERE/f"{group}_B.csv")
    mask = a.passed & b.passed
    if stage == "C":
        mask &= pd.read_csv(HERE/f"{group}_C.csv").passed
    return list(zip(a.loc[mask, "TICID"], a.loc[mask, "track"]))


FIELDS = ["TICID", "sector", "track", "stage", "pdc", "local_ge", "local_max",
          "fourier_ge", "fourier_max", "spectral_error", "clear"]


def run(group, stage):
    lock(HERE/f"{group}_lock.json")
    fits = bank(group)
    rows = {r["TICID"]: r for r in panel(group, stage)}
    jobs = [(rows[tic], fits[str(tic)][track], stage) for tic, track in passes(group, stage)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        out = list(pool.map(work, jobs))
    df = pd.DataFrame(out, columns=FIELDS)
    df.to_csv(HERE/f"{group}_{stage}_controls.csv", index=False, lineterminator="\n",
              float_format="%.13g")
    print(group, stage, len(df), "examined", df.clear.sum(), "strict winners")


if __name__ == "__main__":
    run(*sys.argv[1:])
