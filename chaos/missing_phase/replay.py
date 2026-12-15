"""Compare two three-read phase channels with the same missing measurement."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D = np.pi/32
W = np.array([2, -3, 1])
POST = {"doubler": np.array([1, -2, 1]), "passive": np.array([2, -1, -1])}
GAIN = {"doubler": -2, "passive": 1}


def nancay():
    masks = json.loads((HERE.parent/"bright_grid"/"selection.json").read_bytes())
    with np.load(HERE.parent/"repeat_sky"/"linear.npz", allow_pickle=False) as b:
        for name in ("B1", "B2", "B3"):
            x, off = np.stack([b[f"{name}_{j}"] for j in (0, 1)], axis=1)
            yield name, x, off, masks[name]["cut"]


def read(x, off, start):
    """Use only the three permitted measurements. The blank supplies external noise levels."""
    take = start[:, None] + [0, 1, 3]
    samples = x[:, take]
    sigma = np.sqrt((abs(off)**2).mean(axis=1)/2)
    good = (abs(samples) >= 5*sigma[:, None, None]).all(axis=(0, 2))
    ts = take[good]
    return start[good], *(np.angle(u[:, ts]) @ W for u in (x, off))


def auxiliary(x, off, chosen):
    """Only for the separate complete-exposure comparison."""
    sigma = np.sqrt((abs(off)**2).mean(axis=1)/2)
    both = (abs(x[:, chosen+2]) >= 5*sigma[:, None]).all(axis=0)
    y = np.angle(x[:, chosen[both, None]+np.arange(4)])
    return both, y @ [1, -1, -1, 1], y @ [1, 0, -3, 2]


def compare(r, amp):
    """Return correctness for both signs at each draw, for each band."""
    signs = np.array([1., -1.])[:, None, None]
    return (np.sin(r[..., None, :, :] + amp*signs) >= 0) == (signs == 1)


def tally(ok):
    both = ok.all(axis=-2)
    dims = tuple(i for i in range(ok.ndim) if i != ok.ndim-2)
    return dict(n=int(ok.shape[-1]), tests=both.size, correct=int(both.sum()),
                individual=ok.sum(axis=dims).tolist(), accuracy=float(both.mean()) if both.size else None)


def rate(r, delta):
    a = compare(r, 4*delta)
    b = compare(-r, 2*delta)
    plus = compare(-r, 4*delta)
    x, y = a.all(axis=1), b.all(axis=1)
    return dict(doubler=tally(a), passive=tally(b), twice=tally(plus),
                gained=int((x & ~y).sum()), lost=int((y & ~x).sum()))


def detect(r):
    """r has final axes [band, frame]."""
    if not r.shape[-1]:
        count = np.zeros(r.shape[:-2])
        return dict(shape=count, hemisphere=count, agreement=count, minority=count, passed=count > 0)
    sign = np.sin(r) >= 0
    shape = (-np.cos(8*r)).mean(axis=-1).min(axis=-1)
    hemi = np.cos(2*r).mean(axis=-1).min(axis=-1)
    agree = (sign[..., 0, :] == sign[..., 1, :]).mean(axis=-1)
    minority = np.minimum(sign.mean(axis=-1), (~sign).mean(axis=-1)).min(axis=-1)
    good = ((shape >= .35) & (hemi >= .4) & (agree >= .8) &
            (minority >= .2) & (r.shape[-1] >= 24))
    return dict(shape=shape, hemisphere=hemi, agreement=agree, minority=minority, passed=good)


def draws(r, times, rng):
    n = len(times)
    s = 2*rng.integers(2, size=(64, 2, n))-1
    common = r + s[:, :1]*4*D
    if n:
        np.testing.assert_allclose(np.cos(8*common), -np.broadcast_to(np.cos(8*r), common.shape),
                                   rtol=0, atol=3e-14)
    ideal = np.deg2rad(rng.normal(size=(64, 2, n, 3))) @ W
    alt = 1 - 2*((times//4) % 2)
    return {"shared": common, "independent": r + s*4*D, "ideal": ideal + s[:, :1]*4*D,
            "alternating": r[None]+4*D*alt}


def perturbed(r, state):
    noise = state.normal(0, D, (128, r.shape[1], 3))
    out = {}
    for where in ("before", "after"):
        for den in (4, 2, 1):
            scores = {}
            for k, factor, base in [("doubler", 4, r), ("passive", 2, -r)]:
                error = (noise @ POST[k]) * (GAIN[k] if where == "before" else 1) / den
                scores[k] = tally(compare(base + error[:, None], factor*D))
            out[f"{where}_{den}"] = scores
    return out


def evaluate(records):
    results = {}
    all_rows = {}
    for j, (name, x, off, cut) in enumerate(records):
        signs, state, random = [np.random.default_rng([s, j]) for s in (59001, 59002, 59003)]
        cases = {}
        # Partial windows at the chronological cut never cross it.
        starts = np.arange(0, x.shape[-1]-3, 4)
        h = results[name] = {}
        for label, ix in [("early", starts[starts+3 < cut]), ("late", starts[starts >= cut])]:
            times, r, blank = read(x, off, ix)
            both, flip, reverse = auxiliary(x, off, times)
            d = h[label] = dict(available=len(ix), retained=len(times), four=int(both.sum()),
                                primary=rate(r, D), short=rate(r, D/2), tiny=rate(r, D/4),
                                large=rate(r, 2*D), conjugate=tally(compare(flip, 2*D)),
                                complete=tally(compare(r[:, both], 4*D)),
                                random=tally(compare(random.uniform(-np.pi, np.pi, r.shape), 4*D)),
                                sky=detect(r), blank=detect(blank), reflected=detect(reverse),
                                noise=perturbed(r, state), injections={})
            for k, a in draws(r, times, signs).items():
                stats = detect(a)
                ok = stats.pop("passed")
                cases[k] = cases.get(k, True) & ok
                d["injections"][k] = {key: float(np.median(v)) for key, v in stats.items()}
                d["injections"][k].update(count=len(ok), passed=int(ok.sum()))
        h["joint"] = {k: int(v.sum()) for k, v in cases.items()}
        for k, v in cases.items():
            all_rows[k] = all_rows.get(k, True) & v
    results["joint"] = {k: int(v.sum()) for k, v in all_rows.items()}
    return json.loads(json.dumps(results, default=lambda v: v.item(), allow_nan=False))


if __name__ == "__main__":
    d = evaluate(nancay())
    path = HERE / "results.json"
    if not path.exists():
        path.write_bytes((json.dumps(d, indent=2) + "\n").encode())
    for name in ("B1", "B2", "B3"):
        v = d[name]["late"]
        print(name, v["retained"], v["four"], v["primary"], v["conjugate"], v["complete"])
        print(v["sky"], d[name]["joint"])
        print({k: tuple(round(x["accuracy"], 4) for x in z.values()) for k, z in v["noise"].items()})
    print(d["joint"])
