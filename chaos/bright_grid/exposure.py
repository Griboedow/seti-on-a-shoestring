"""Select contiguous evaluation intervals using polarized amplitude only."""
import hashlib
import json
import sys
import numpy as np
from lock import HERE, PLAN, pin

N = 1875
BURSTS = ("B1", "B2", "B3")


def data():
    with np.load(HERE.parent / "repeat_sky" / "linear.npz", allow_pickle=False) as f:
        for name in BURSTS:
            x, off = np.stack([f[f"{name}_{j}"] for j in (0, 1)], axis=1)
            assert x.shape == off.shape == (2, N)
            assert np.isfinite(x).all() and np.isfinite(off).all()
            yield name, x, off


def weights(x, off):
    sigma = np.sqrt(np.mean(abs(off)**2, axis=1, keepdims=True) / 2)
    assert np.all(sigma > 0)
    r = (abs(x) / sigma).min(axis=0)
    return np.where(r >= 5, np.minimum(1, (r/20)**2), 0.), sigma


def products(w):
    return [w, np.minimum(w[:-1], w[1:]),
            np.minimum.reduce([w[:-2], w[1:-1], w[2:]])]


def split(w):
    total = np.cumsum(products(w)[2])
    return int(np.searchsorted(total, 0.4*total[-1])) + 3 if total[-1] else 750


def effective(w):
    den = w @ w
    return float(w.sum()**2 / den) if den else 0.


def run_lengths(w):
    edges = np.diff(np.r_[0, w > 0, 0].astype(int))
    return np.flatnonzero(edges == -1) - np.flatnonzero(edges == 1)


def regions(w, cut):
    for lo, hi in ((0, cut), (cut, N)):
        sub = w[lo:hi]
        wt = products(sub)
        neff = [effective(v) for v in wt]
        yield slice(lo, hi), wt, min(neff) >= 32, neff


def selection(create=False):
    pin("plan", PLAN)
    result = {}
    for name, x, off in data():
        w, sigma = weights(x, off)
        cut = split(w)
        spec = dict(cut=cut, reverse_cut=split(w[::-1]),
                    off_sigma=np.round(sigma.ravel(), 8).tolist(),
                    active_sha256=hashlib.sha256(np.packbits(w > 0).tobytes()).hexdigest(),
                    exposure=[])
        for ix, wt, good, eff in regions(w, cut):
            runs = run_lengths(w[ix])
            spec["exposure"].append(dict(start=ix.start, stop=ix.stop,
                active=[int(np.count_nonzero(v)) for v in wt],
                effective=[round(v, 5) for v in eff],
                runs=len(runs), longest=int(runs.max(initial=0)), coverage=bool(good)))
        result[name] = spec
    path = HERE / "selection.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(result, indent=2) + "\n").encode())
    if result != json.loads(path.read_text()):
        raise ValueError("Frozen masks, exposure or cut changed")
    return result


if __name__ == "__main__":
    print(json.dumps(selection("--create" in sys.argv), indent=2))
