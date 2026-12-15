"""Cross-copy moments for an independently seeded half-sample calibration."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE / "half_sample"))
from receiver import LAGS, NT, first_gate, inject, normalize, save, stars, tent
from challenge import extra_waveform

SEED = 3401279
CASES = [("tent", a) for a in (.5, 1., 2.)] + [
    (k, 1.) for k in ("copied_noise", "exponential", "reverse", "shots",
                      "long_shots", "logistic", "memory")]
SOURCES = ("protocol.md", "evaluate.py", "../half_sample/receiver.py", "../half_sample/challenge.py",
           "../pairs.py", "../inject.py", "../extension/validation.csv", "../extension/archive.csv",
           "../intervals/discovery.csv", "../intervals/later.csv")


def hashes():
    return {f: hashlib.sha256((HERE / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in SOURCES}


def check_lock():
    if hashes() != json.loads((HERE / "lock.json").read_text()):
        raise ValueError("Check frozen sources")


def new_reference(lag, seed, kind):
    rng = np.random.default_rng(seed)
    phase = rng.integers(2*lag, size=(12, 1))
    size = NT//2 + 2*lag
    if kind == "logistic":
        ref = np.sin(np.pi * tent(12, size, rng) / 2)**2
    elif kind == "memory":
        g = rng.normal(size=(12, size + 1))
        ref = g[:, 1:] - (g[:, :-1]**2 - 1)/2
    else:
        raise ValueError(kind)
    t = np.arange(NT)[None, :] + phase
    index = (t//(2*lag))*lag + t % lag
    return normalize(np.take_along_axis(ref, index, axis=1))


def mixture(x, lag, seed, kind, amp):
    if kind not in ("logistic", "memory", "reverse", "long_shots"):
        return inject(x, lag, seed, kind, amp)
    make = new_reference if kind in ("logistic", "memory") else extra_waveform
    wave = make(lag, seed, kind).reshape(x[::2].shape)
    wave[..., :-1] = (wave[..., :-1] + wave[..., 1:])/2
    y = x.copy()
    y[::2] = normalize(x[::2] + amp*wave)
    return y


def halves(x, lag):
    """Same phase search as receiver.aligned, retaining separate, trimmed halves."""
    nframes = NT//(2*lag) - 1
    n = 2*lag*nframes
    profile = (x[:, :n]*x[:, lag:lag+n]).reshape(len(x), nframes, 2*lag).sum(1)
    circular = np.tile(profile, 2)
    sums = np.lib.stride_tricks.sliding_window_view(circular, lag, axis=1).sum(-1)
    start = np.argmax(sums[:, :2*lag], axis=1)
    frames = np.take_along_axis(x, start[:, None] + np.arange(n), axis=1)
    blocks = frames.reshape(len(x), nframes, 2, lag)[..., :-1]
    return blocks[:, :, 0], blocks[:, :, 1]


def products(a, b):
    mean = lambda v: np.mean(v, axis=(-2, -1))
    q = mean(a*b)
    c = [mean((a[..., :-d]*b[..., d:] + b[..., :-d]*a[..., d:])/2) for d in (1, 2)]
    m = mean(((a+b)[..., :-2]*a[..., 2:]*b[..., 2:]
              - a[..., :-2]*b[..., :-2]*(a+b)[..., 2:])/2)
    return np.stack((q, *c, m), axis=-1)


def gates(q, r1, r2, d):
    return int(q > .10 and abs(r1-.5) < .24 and abs(r2) < .24 and .15 < d < .9)


def estimate(x, lag):
    usable = x[np.isfinite(x).all(axis=1)]
    if len(usable) < 3:
        return dict(n=len(usable), q="", rho1="", rho2="", D="", passed=0)
    q, c1, c2, m = products(*halves(usable, lag)).mean(axis=0)
    r1, r2, d = (c1/q, c2/q, m/q**1.5) if q > 0 else (np.nan,)*3
    return dict(n=len(usable), q=q, rho1=r1, rho2=r2, D=d, passed=gates(q, r1, r2, d))


def trialset():
    for star, background, original in stars(BASE / "extension"):
        for tile in range(32):
            idx = tile % 4
            lag = LAGS[idx]
            key = [SEED, int(star[3:]), tile]
            x = background[:, :, tile, :]
            off = [estimate(scan, lag) for scan in x[3::2]]
            for kind, amp in CASES:
                y = mixture(x, lag, key, kind, amp)
                pair = first_gate(y, original, tile, idx)
                on = [estimate(scan, lag) for scan in y[2::2]]
                covered = all(r["n"] >= 3 for r in on + off)
                shape = int(covered and all(r["passed"] for r in on) and not any(r["passed"] for r in off))
                row = dict(star=star, tile=tile, lag=lag, model=kind, rms=amp, pair=pair,
                           covered=int(covered), shape=shape, both=pair*shape)
                for prefix, scores in zip(("on1", "on2", "off1", "off2"), on + off, strict=True):
                    row.update({prefix + "_" + k: v for k, v in scores.items()})
                yield row


def totals(rows):
    by_case = defaultdict(list)
    for r in rows:
        by_case[r["model"], float(r["rms"])].append(r)
    for kind, amp in CASES:
        group = by_case[kind, amp]
        values = {k: sum(int(r[k]) for r in group) for k in ("covered", "pair", "shape", "both")}
        yield dict(model=kind, rms=amp, trials=len(group), **values)


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        with (HERE / "lock.json").open("x", encoding="utf-8") as f:
            f.write(json.dumps(hashes(), indent=2) + "\n")
    elif sys.argv[1:] == ["run"]:
        check_lock()
        rows = list(trialset())
        save(HERE / "trials.csv", rows)
        save(HERE / "counts.csv", list(totals(rows)))
    else:
        raise SystemExit("Use evaluate.py run with the recorded lock.")
