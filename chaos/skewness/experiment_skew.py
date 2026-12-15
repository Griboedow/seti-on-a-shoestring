"""An extra target-only skewness check on the frozen cross-copy test."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE / "moment_match"))
from experiment import L, check, control
from evaluate import LAGS, estimate, first_gate, halves, mixture, save, stars

TENT = -3*np.sqrt(6)/8
MATCHED = -(5*L-2)/(8*np.sqrt(L))
CUT = (TENT + MATCHED)/2
MODELS = ("tent", "matched", "memory")


def hashes():
    return {f: hashlib.sha256((HERE / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in ("experiment_skew.py", "protocol.md", "../moment_match/lock.json")}


def check_lock():
    check()
    if json.loads((HERE / "lock.json").read_text()) != hashes():
        raise ValueError("Check frozen method")


def skew(x, lag, q):
    if q <= 0:
        return np.nan
    a, b = halves(x[np.isfinite(x).all(axis=1)], lag)
    return (a*b*(a+b)/2).mean(axis=(1, 2)).mean()/q**1.5


def trials():
    for star, background, original in stars(BASE / "extension"):
        for tile in range(32):
            idx = tile % 4
            lag = LAGS[idx]
            seed = [283591, int(star[3:]), tile]
            x = background[:, :, tile, :]
            off = [estimate(scan, lag) for scan in x[3::2]]
            for amp in (1, 2):
                for kind in MODELS:
                    y = (control(x, lag, seed, amp) if kind == "matched"
                         else mixture(x, lag, seed, kind, amp))
                    pair = first_gate(y, original, tile, idx)
                    on = [estimate(scan, lag) for scan in y[2::2]]
                    if any(s["n"] < 3 for s in on + off):
                        raise ValueError("Missing coverage")
                    shape = int(all(r["passed"] for r in on) and not any(r["passed"] for r in off))
                    s1, s2 = (skew(scan, lag, r["q"]) for scan, r in zip(y[2::2], on, strict=True))
                    gate = int(s1 > CUT and s2 > CUT)
                    yield dict(star=star, tile=tile, lag=lag, model=kind, rms=amp, pair=pair,
                               on1=on[0]["passed"], on2=on[1]["passed"],
                               off1=off[0]["passed"], off2=off[1]["passed"],
                               S1=s1, S2=s2, skew=gate, shape=shape, old=pair*shape,
                               new=pair*shape*gate)


def run():
    check_lock()
    rows = list(trials())
    save(HERE / "trials.csv", rows)
    totals = []
    for amp in (1, 2):
        for kind in MODELS:
            data = [r for r in rows if r["rms"] == amp and r["model"] == kind]
            scores = [r[k] for r in data for k in ("S1", "S2")]
            counts = {k: sum(r[k] for r in data) for k in ("pair", "shape", "skew", "old", "new")}
            totals.append(dict(rms=amp, model=kind, trials=len(data),
                               median_S=np.nanmedian(scores), **counts))
    save(HERE / "counts.csv", totals)


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        check()
        with (HERE / "lock.json").open("x", encoding="utf-8") as f:
            f.write(json.dumps(hashes(), indent=2) + "\n")
    elif sys.argv[1:] == ["run"]:
        run()
    else:
        raise SystemExit("Use experiment_skew.py run with the recorded lock.")
