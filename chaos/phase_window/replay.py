"""Paired counterfactual phase decisions using archived complex projections."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"return_phase"
INPUTS = ["plan.md", "replay.py", "../return_phase/projections.csv", "../return_phase/forecast.json"]
DELTA = 1/1024
EPSILON = 1/16384
DRIFT = 1/32768
ARMS = ("weak", "doubling", "linear_gain", "direct", "uncertain")


def lock(create=False):
    path = HERE/"lock.json"
    hashes = {f: hashlib.sha256((HERE/f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
              for f in INPUTS}
    if not path.exists() and create:
        path.write_bytes((json.dumps(hashes, indent=2)+"\n").encode())
    assert hashes == json.loads(path.read_text())


def displacement(h, arm):
    eps = DELTA if arm == "uncertain" else EPSILON
    g = 1 if arm in ("weak", "direct") else 2
    command = .25 if arm == "direct" else min(.25/g**h, DELTA)
    a, e = command, eps
    for _ in range(h):
        a = g*a
        e = g*e+DRIFT
    return command, a, e


def scores(delta, a, e):
    """Distance to the nearest point of maximal decision margin, measured in turns."""
    targets = np.array([-1., 1.])[:, None, None]
    relative = delta+targets*(a-.25)
    distance = np.abs((relative+.5) % 1-.5)
    return (distance < .25).sum(axis=(0, 1)), (distance+e < .25).sum(axis=(0, 1))


def run():
    data = pd.read_csv(SOURCE/"projections.csv")
    dt = json.loads((SOURCE/"forecast.json").read_text())["fit"]["seconds_per_step"]
    out = []
    for source, d in data.groupby("source", sort=False):
        z = d.assign(value=d.real+1j*d.imag).pivot(index="step", columns="tone", values="value")
        assert list(z.columns) == list(range(-16, 17)) and list(z.index) == list(range(len(z)))
        z = z.to_numpy()
        assert np.isfinite(z).all() and (abs(z) > 0).all()
        for h in range(1, 17):
            theta = np.angle(z[h:]*z[:-h].conj())/(2*np.pi)
            for arm in ARMS:
                u, a, e = displacement(h, arm)
                hits, certified = scores(theta, a, e)
                total = 2*len(theta)
                refs = np.delete(certified, 16)
                out.append(dict(source=source, h=h, seconds=dt*h, arm=arm,
                                kick_deg=u*360, offset_deg=a*360, error_deg=e*360,
                                overlap=e >= a, alternatives=total, correct=hits[16],
                                certified=certified[16], fraction=certified[16]/total,
                                median_ref=np.median(refs)/total, best_ref=refs.max()/total))
    return pd.DataFrame(out)


if __name__ == "__main__":
    lock(True)
    rows = run()
    rows.to_csv(HERE/"decisions.csv", index=False, lineterminator="\n", float_format="%.13g")
    for name, d in rows.groupby("source"):
        print(name)
        print(d.pivot(index="h", columns="arm", values="fraction").round(3).to_string())
