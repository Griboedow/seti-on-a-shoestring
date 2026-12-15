"""Apply the declared four-read model to retained measurements and matched controls."""
import csv
import json
from pathlib import Path

import numpy as np

from packet import ROWS, PASSIVE, packets, score, D, interventions, evidence

HERE = Path(__file__).resolve().parent


def nancay():
    masks = json.loads((HERE.parent/"bright_grid"/"selection.json").read_bytes())
    with np.load(HERE.parent/"repeat_sky"/"linear.npz", allow_pickle=False) as b:
        for name in ("B1", "B2", "B3"):
            x, off = np.stack([b[f"{name}_{j}"] for j in (0, 1)], axis=1)
            yield name, x, off, masks[name]["cut"]


def run(records):
    rates, diagnostics, counts = [], [], []
    all_cases = {}
    for j, (name, x, off, cut) in enumerate(records):
        signs, state = [np.random.default_rng([s, j]) for s in (4961, 4962)]
        one = {}
        for offset in range(4):
            for half, y, z, n, frames in packets(x, off, cut, offset):
                base = dict(burst=name, half=half, offset=offset, n=len(y), available=n)
                modes = {"sky": y}
                if offset == 0:
                    modes.update(blank=z, reverse=y[..., ::-1])
                for track, noise in modes.items():
                    r = noise @ ROWS["gain4"][2]
                    info = evidence(r)
                    diagnostics.append(dict(**base, track=track, **info))
                if offset:
                    continue
                def rate(k, mode, delta=D, noise=None, when=None):
                    v = score(y, n, k, delta, noise, when)
                    rates.append(dict(burst=name, half=half, method=k, case=mode, **v))
                for k in ROWS:
                    for m in (128, 64, 32, 16):
                        rate(k, f"pi/{m}", np.pi/m)
                for t in (0, 2):
                    rate("gain4", f"shift{t-1:+}", when=t)
                draws = state.normal(size=(128, len(y), 3))
                for m in (4, 2):
                    for k in ("gain4", "conjugate", *PASSIVE[:3]):
                        rate(k, f"noise/{m}", noise=draws*(D/m))
                for mode, r in interventions(y, signs, frames).items():
                    v = evidence(r)
                    passed = np.atleast_1d(v["passed"])
                    one[mode] = one.get(mode, True) & passed
                    counts.append(dict(burst=name, half=half, mode=mode, n=len(passed), passes=int(passed.sum()),
                                       **{k: float(np.median(v[k])) for k in v if k != "passed"}))
        for mode, passed in one.items():
            all_cases[mode] = all_cases.get(mode, True) & passed
            counts.append(dict(burst=name, half="both", mode=mode, n=len(passed), passes=int(passed.sum())))
    for mode, passed in all_cases.items():
        counts.append(dict(burst="All", half="both", mode=mode, n=len(passed), passes=int(passed.sum())))
    return {"rates": rates, "sky": diagnostics, "injections": counts}


def tables(rows, where=HERE):
    for stem, data in rows.items():
        path = where/(stem + ".csv")
        if not path.exists():
            with path.open("w", newline="") as out:
                w = csv.DictWriter(out, list(data[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(data)
        with path.open(newline="") as src:
            for a, b in zip(data, csv.DictReader(src), strict=True):
                for key, v in b.items():
                    ref = a.get(key)
                    if isinstance(ref, (float, np.floating)):
                        assert np.isclose(float(v), ref, rtol=2e-10, atol=1e-11), (stem, key)
                    else:
                        assert v == ("" if ref is None else str(ref)), (stem, key, v, ref)


def describe(d):
    for row in d["rates"]:
        if row["half"] == "late" and row["case"] == "pi/32":
            print(row["burst"], row["method"], row["both"], row["trials"],
                  round(row["retained"] or 0, 4), round(row["gross"] or 0, 4))
    for row in d["injections"]:
        if row["half"] == "both":
            print(row["burst"], row["mode"], row["passes"], row["n"])


if __name__ == "__main__":
    data = run(nancay())
    tables(data)
    describe(data)
