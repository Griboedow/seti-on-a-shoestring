"""Held-level signals integrated on the good TESS exposure times."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
from pathlib import Path
import sys

# On Windows the worker inherits the archived detector's directory on sys.path.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from survey import HERE, load, manifests, verify_lock, write_table
from receiver import Exposure, score, TOL

import numpy as np
import pandas as pd

CASES = [("tent", m) for m in (1000, 3000, 10000)]
CASES += [(s, 10000) for s in ("zigzag", "uncoded", "independent", "flip", "sine")]
CASES += [("untouched", 0)]


def latent(tic):
    rng = np.random.default_rng([338721, int(tic)])
    return rng.uniform(3.5, 9.5), int(rng.integers(5, 13)), int(rng.integers(2)), rng.uniform(.35, .65)


def orbit(n, peak, kind, rng):
    if kind == "independent":
        return rng.random(n)
    widths = [.24, .47, .29] if kind == "zigzag" else [peak, 1-peak]
    left = np.r_[0., np.cumsum(widths)[:-1]].tolist()
    state = [rng.random()]
    for j in rng.choice(len(widths), n-1, p=widths).tolist():
        state.append(left[j]+widths[j]*(1-state[-1] if j == 1 else state[-1]))
    return np.array(state[::-1])


def stream(n, width, label, peak, kind, rng):
    bits = rng.integers(2, size=n)
    if kind != "uncoded":
        words = bits[:n//width*width].reshape(-1, width)
        words[:, -1] = np.bitwise_xor.reduce(words[:, :-1], axis=1) ^ label
    return (2*bits-1)*(.3+.7*orbit(n, peak, kind, rng))


def integrate(values, edges, centres):
    area = np.r_[0., np.cumsum(values*np.diff(edges))]

    def at(t):
        j = np.searchsorted(edges, t, side="right")-1
        assert j.min() >= 0 and j.max() < len(values)
        return area[j]+values[j]*(t-edges[j])

    return at(centres+.5)-at(centres-.5)


def add(v, tic, stage, kind, ppm):
    if kind == "untouched":
        return v
    p, w, label, peak = latent(tic)
    p *= 1+.003*stage
    rng = np.random.default_rng([447133, int(tic), stage])
    phase = rng.random()
    if kind == "sine":
        x = sum(c*np.sinc(j/p)*np.sin(2*np.pi*j*(v.t/p+phase))
                for j, c in enumerate([.55, .30, .15], 1))
    else:
        n = int(np.ceil((v.t[-1]+.5)/p))+3
        values = stream(n, w, label ^ int(kind == "flip" and stage), peak, kind, rng)
        x = integrate(values, p*(np.arange(n+1)-phase), v.t)
    y = v.values.copy()
    scale = np.median(y[0])*ppm*1e-6
    y[:2] += scale*np.array([[1.], [v.crowd]])*x
    return Exposure(v.cad, v.t, y, v.crowd)


def selection():
    rows = []
    for stage in ("A", "B"):
        d = manifests(stage)
        d = d[(d["sample"] == "hosts") & (d.crowd >= .8) & (d.status == "ok")]
        rows.append({x["TICID"]: x for x in d.drop_duplicates("TICID").to_dict("records")})
    first, last = rows
    tics = sorted(first.keys() & last.keys(), key=lambda t: hashlib.sha256(str(t).encode()).digest())
    return [(first[t], last[t]) for t in tics[:32]]


def run_pair(pair):
    tic = pair[0]["TICID"]
    original = [load(r) for r in pair]
    p, w, label, peak = latent(tic)
    rows = []
    for kind, ppm in CASES:
        a, b = [add(v, tic, i, kind, ppm) for i, v in enumerate(original)]
        u, model = score(a)
        v = score(b, u, model)[0] if model is not None else {"status": "no_A"}
        correct = (abs(u.get("period", 0)/p-1) <= TOL and
                   abs(v.get("period", 0)/(1.003*p)-1) <= TOL)
        passed = v.get("joint", False)
        hit = (kind in ("tent", "zigzag") and passed and correct and
               u.get("width") == w and u.get("parity") == label)
        row = dict(TICID=tic, sector_a=pair[0]["sector"], sector_b=pair[1]["sector"],
                   waveform=kind, ppm=ppm, period=p, width=w, parity=label, peak=peak,
                   correct_periods=correct, recovered=hit)
        for key in ("clock_pair", "law_pair", "code_pair", "joint"):
            row[key] = v.get(key, False)
        for suffix, result in (("a", u), ("b", v)):
            for key in ("status", "period", "power", "score", "loss", "width", "parity",
                        "words", "bad", "raw_bad", "sky_bad", "imbalance"):
                row[key+"_"+suffix] = result.get(key)
        rows.append(row)
    return rows


if __name__ == "__main__":
    verify_lock()
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = [r for result in pool.map(run_pair, selection()) for r in result]
    write_table("injections.csv", rows)
    d = pd.DataFrame(rows)
    print(d.groupby(["waveform", "ppm"])[["clock_pair", "law_pair", "code_pair",
                                         "joint", "recovered"]].sum().to_string())
