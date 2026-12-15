"""Trajectory controls on the unchanged masked and normalized Green Bank backgrounds."""
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import numpy as np
from scipy.signal import lfilter

from acquire import HERE, inputs
from grammar import discover, later, decide, diagnostics, final
from search import cached, locked

CASES = [("ternary", a) for a in (.5, 1., 2., 4.)]
CASES += [(s, 2.) for s in ("four", "fractional", "shared", "independent", "sticky", "oscillator", "cycle")]
CYCLE = np.array([0, 0, 1, 0, 2, 1, 1, 2, 2])


def width(g, t):
    return int(np.random.default_rng([8447, g, t]).choice([4, 6, 8]))


def draw_symbols(rng, k, n, name):
    if name == "cycle":
        return np.resize(np.roll(CYCLE, rng.integers(9)), n)
    if name == "sticky":
        changes = rng.choice(3, size=n, p=[.80, .10, .10])
        return (rng.integers(3)+np.cumsum(changes))%3
    if name == "independent":
        return rng.integers(k, size=n)
    state = rng.integers(k, size=2).tolist()
    for data in rng.integers(1, 3, size=n-2).tolist():
        state.append((state[-1]+state[-2]+data)%k)
    return np.array(state)


def generate(name, w, seed, n=2048):
    rng = np.random.default_rng(seed)
    if name == "oscillator":
        r = .975
        z = lfilter([1.], [1., -2*r*np.cos(2*np.pi/(w*3.1)), r*r], rng.normal(size=n+500))[500:]
        return (z-z.mean())/z.std()
    step = w*1.05 if name == "fractional" else w
    k = 4 if name == "four" else 3
    edges = np.arange(n+1)/step + rng.random()
    index = edges.astype(int)
    s = draw_symbols(rng, k, index[-1]+1, name)
    levels = (s-(k-1)/2)/np.sqrt((k*k-1)/12)
    total = np.r_[0., levels.cumsum()][index]+(edges-index)*levels[index]
    return np.diff(total)*step


def experiment(x, g, tile, name, rms):
    w = width(g, tile)
    y = x.copy()
    for i in range(6):
        if i%2 and name != "shared":
            continue
        for j in range(4):
            y[i, j] += rms*generate(name, w, [4129, g, tile, i, j])
    fit, a = discover(y[:2])
    s = [a, later(y[2:4], fit), later(y[4:], fit)]
    out = dict(group=g, tile=tile, model=name, rms=rms, width=w, **decide(s))
    for k in ("width", "alphabet", "depth"):
        out["fit_"+k] = fit[k] if fit else ""
    for j, tag in enumerate(("b", "c")):
        stats = diagnostics(y[2*j+2], fit, [40227, g, tile, j]) if out["preliminary"] else {}
        for k in ("pairs_ge", "spectrum_ge"):
            out[tag+"_"+k] = stats.get(k, "")
    out["retained"] = final(out)
    out["nominal"] = int(out["retained"] and name in ("ternary", "four")
                         and fit["width"] == w and fit["alphabet"] == (4 if name == "four" else 3))
    return out


def group(task):
    g, seq, hashes = task
    x = cached(seq, hashes)
    return [experiment(x[:, tile], g, tile, name, rms)
            for tile in [(5*g+j)%32 for j in (1, 9, 17, 25)] for name, rms in CASES]


def totals(data):
    groups = defaultdict(list)
    for r in data:
        groups[r["model"], float(r["rms"])].append(r)
    for name, rms in CASES:
        rows = groups[name, rms]
        yield dict(model=name, rms=rms, attempted=len(rows), **{
            k:sum(int(r[k]) for r in rows) for k in ("usable", "preliminary", "retained", "nominal")})


if __name__ == "__main__":
    locked()
    hashes = {r["key"]: r["digest"] for f in ("training.csv", "later.csv") for r in inputs.read(HERE/f)}
    seq = inputs.schedule()
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(group, [(g, seq[6*g:6*g+6], hashes) for g in range(28)]))
    rows = [r for lst in out for r in lst]
    inputs.save(HERE/"trials.csv", rows)
    inputs.save(HERE/"recovery.csv", list(totals(rows)))
    for r in totals(rows):
        print(r)
