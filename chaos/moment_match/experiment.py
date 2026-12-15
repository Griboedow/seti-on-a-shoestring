"""An exact stochastic match to the frozen receiver's population moments."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE / "moments"))
from evaluate import (LAGS, NT, check_lock, estimate, first_gate, mixture, normalize,
                      save, stars)

L = 1875/128
SEED = 7936105


def hashes():
    return {f: hashlib.sha256((HERE / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in ("experiment.py", "protocol.md", "../moments/lock.json")}


def check():
    check_lock()
    if hashes() != json.loads((HERE / "lock.json").read_text()):
        raise ValueError("Check frozen sources")


def control(x, lag, seed, amp):
    rng = np.random.default_rng(seed)
    phase = rng.integers(2*lag, size=(12, 1))
    u = rng.random(size=(12, NT//2 + 2*lag + 1))
    p = .5/(1+L)
    g = np.sqrt(1+L)*np.where(u < p, -1., np.where(u < 2*p, 1., 0.))
    ref = (g[:, 1:] - (g[:, :-1]**2 - 1)/np.sqrt(L))/np.sqrt(2)
    t = np.arange(NT)[None, :] + phase
    index = (t//(2*lag))*lag + t % lag
    wave = normalize(np.take_along_axis(ref, index, axis=1)).reshape(x[::2].shape)
    wave[..., :-1] = (wave[..., :-1] + wave[..., 1:])/2
    y = x.copy()
    y[::2] = normalize(x[::2] + amp*wave)
    return y


def trials():
    for star, background, original in stars(BASE / "extension"):
        for tile in range(32):
            idx = tile % 4
            lag = LAGS[idx]
            seed = [SEED, int(star[3:]), tile]
            x = background[:, :, tile, :]
            off = [estimate(scan, lag) for scan in x[3::2]]
            for amp in (1, 2):
                for kind in ("tent", "matched"):
                    y = (mixture(x, lag, seed, kind, amp) if kind == "tent"
                         else control(x, lag, seed, amp))
                    pair = first_gate(y, original, tile, idx)
                    on = [estimate(scan, lag) for scan in y[2::2]]
                    if any(s["n"] < 3 for s in on + off):
                        raise ValueError("Missing coverage")
                    shape = int(all(r["passed"] for r in on) and not any(r["passed"] for r in off))
                    row = dict(star=star, tile=tile, lag=lag, rms=amp, model=kind,
                               pair=pair, shape=shape, both=pair*shape)
                    for name, result in zip(("on1", "on2", "off1", "off2"), on+off, strict=True):
                        row.update({name+"_"+k: v for k, v in result.items() if k != "n"})
                    yield row


def run():
    check()
    rows = list(trials())
    save(HERE / "trials.csv", rows)
    summary = []
    for amp in (1, 2):
        for kind in ("tent", "matched"):
            data = [r for r in rows if r["rms"] == amp and r["model"] == kind]
            counts = {k: sum(r[k] for r in data) for k in ("pair", "shape", "both")}
            summary.append(dict(rms=amp, model=kind, trials=len(data), **counts))
    save(HERE / "counts.csv", summary)


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        check_lock()
        with (HERE / "lock.json").open("x", encoding="utf-8") as f:
            f.write(json.dumps(hashes(), indent=2) + "\n")
    elif sys.argv[1:] == ["run"]:
        run()
    else:
        raise SystemExit("Use experiment.py run with the recorded lock.")
