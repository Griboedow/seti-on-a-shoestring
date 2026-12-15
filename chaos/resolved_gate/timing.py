"""Additional conditional timing stress. Never retime the observed search."""
import hashlib
import sys

import numpy as np
import pandas as pd

from scan import SECTORS, CHUNK, profiles, result, schedule, split, test
from source import HERE, OLD, entries, sectors, pin, table

DESIGN = ["results_lock.json", "timing.md", "timing.py"]
FINAL = ["timing_lock.json", "offsets.npz", "timing.csv"]


def times(create=False):
    from astropy.io import fits
    samples = {}
    for r, x in entries():
        if r.sector not in SECTORS:
            continue
        path = OLD/"scratch"/r.url.split("/")[-1]
        if not path.exists():
            path = HERE/"scratch"/path.name
        assert hashlib.sha256(path.read_bytes()).hexdigest() == r.sha256
        with fits.open(path, memmap=False) as h:
            c, t = h[1].data["CADENCENO"].astype(int), h[1].data["TIME"]
            mask = np.isfinite(x[0, c-r.first])
            if r.sector == 53:
                first, origin = c[mask][0], t[mask][0]
            elapsed = (t[mask]-origin)*86400.-20.*(c[mask]-first)
            assert np.isfinite(elapsed).all() and np.max(np.abs(elapsed)) < 320
            raw = np.zeros(x.shape[1], dtype=np.int16)
            raw[c[mask]-r.first] = np.rint(100.*elapsed).astype(np.int16)
            samples[str(r.sector)] = split(raw, r.first)
    path = HERE/"offsets.npz"
    if create and not path.exists():
        np.savez_compressed(path, **samples)
    with np.load(path) as old:
        for key in samples:
            np.testing.assert_array_equal(old[key], samples[key])


def dim(n, i, s, shift):
    bits = np.random.default_rng([68831, i, s]).integers(2, size=n*60+8)
    def blocked(t):
        word = (t-i)//36+1
        assert word.min() >= -3 and word.max() <= len(bits)-4
        return ((t-i)%6//3 != (bits[word]+(t-i)//6)%2).astype(float)
    native = np.arange(n*CHUNK).reshape(n, CHUNK)
    assert np.array_equal(blocked(native), schedule("alt", i, s, n)[1])
    start = native+shift
    a = np.floor(start).astype(int)
    return (1-(start-a))*blocked(a)+(start-a)*blocked(a+1)


def stress(create=False):
    pin("timing_lock.json", DESIGN)
    data = sectors()
    rows = []
    with np.load(HERE/"offsets.npz") as clock:
        for case in ("half", "barycentric"):
            for i in range(36):
                outcome = dict(case=case, origin=i)
                accept = []
                for s in SECTORS:
                    x, meta = data[s]
                    shift = -.5 if case == "half" else clock[str(s)]/2000.
                    depth = .02*np.array([meta.crowd, 1.])[:, None, None]
                    y = x*(1-depth*dim(x.shape[1], i, s, shift))
                    z = test(*profiles(y)[:2], s)
                    if s == 53:
                        anchor = int(z["peak"][0])
                    for j, k in enumerate(("sap", "pdc")):
                        r = result(z, j, anchor, s == 53)
                        outcome[f"s{s}_{k}"] = r["peak"]
                        accept.append(r["passed"])
                outcome.update(blind=all(accept), nearest=all(accept) and anchor in (i, (i+1)%36))
                rows.append(outcome)
    df = pd.DataFrame(rows)
    table("timing", df, create)
    pin("timing_receipt.json", FINAL, create)
    print(df.groupby("case")[["blind", "nearest"]].sum())


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        pin("timing_lock.json", DESIGN, True)
    elif sys.argv[1:] == ["run"]:
        pin("timing_lock.json", DESIGN)
        times(True)
        stress(True)
    else:
        sys.exit("Use freeze or run")

