"""Controlled signed-path tests based on measured signal and background spectra."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d
from data import HERE, BLOCKS, LENGTH, TARGETS, FIT, TEST, save
from receiver import measure, series

PARTS = (FIT, *TEST)
LEVELS = (.05, .10, .20, .40, .80)
CASES = [(kind, a) for kind in ("chaos", "iid") for a in LEVELS]
CASES += [(kind, .4) for kind in ("all_noise", "steady", "smooth", "timer")]
CASES += [("absent", 0.)]
TRIALS = 24


def covariance(x):
    v = np.fft.fft(x.astype(complex), axis=-1, norm="ortho")
    c = np.einsum("ibf,jbf->fij", v, v.conj())/v.shape[1]
    return uniform_filter1d(c, 9, axis=0, mode="wrap")


def factor(c):
    value, basis = np.linalg.eigh(c)
    z = basis*np.sqrt(np.maximum(value, 0))[:, None, :]
    # Double the synthesis interval. The 512 central samples have guard space
    # for the incoming delayed wave without a cyclic echo across a block edge.
    return np.repeat(z, 2, axis=0)


@lru_cache(maxsize=12)
def channels(name, stage):
    with np.load(HERE/(stage+".npz")) as f:
        x = f[name]
    center, lower, upper = [covariance(a) for a in x]
    noise = (lower+upper)/2
    src = center-noise
    excess = np.trace(src, axis1=1, axis2=2).real.mean()
    assert excess > 0
    s, n = factor(src), factor(noise)
    s *= np.sqrt(excess/np.mean(np.sum(abs(s)**2, axis=(1, 2))))
    cut = -1.
    if stage in TEST:
        cut = np.sort(pd.read_csv(HERE/(stage+"_null.csv")).maximum)[-2]
    off = -1.
    if stage == "far" and name == "S1665":
        off = pd.read_csv(HERE/"off_scores.csv").R.iloc[0]+.10
    return s, n, x[1:], cut, off


def shape(a, z):
    v = np.fft.fft(z, axis=-1)
    return np.fft.ifft(np.einsum("fij,jbf->ibf", a, v), axis=-1)


def model(name, stage, index):
    signal, noise, flanks, cut, off = channels(name, stage)
    rng = np.random.default_rng([73611, list(TARGETS).index(name), index, PARTS.index(stage)])
    shape0 = (2, BLOCKS, 2*LENGTH)
    n = shape(noise, (rng.normal(size=shape0)+1j*rng.normal(size=shape0))/np.sqrt(2))
    iid = np.cos(rng.uniform(0, 2*np.pi, size=(2, *shape0)))
    chaos = np.empty_like(iid)
    chaos[..., 0] = iid[..., 0]
    for j in range(1, 2*LENGTH):
        chaos[..., j] = 2*chaos[..., j-1]**2-1
    signals = [shape(signal, u[0]+1j*u[1]) for u in (chaos, iid)]
    width = (16, 32, 64)[index % 3]
    lag = int(np.random.default_rng([2080, index]).integers(4, 33))
    origin = int(rng.integers(8))*width//8
    phase = np.exp(1j*rng.uniform(-np.pi, np.pi))
    t = np.arange(LENGTH)
    k = (t-origin)//width+1
    bits = rng.choice([-1, 1], size=(BLOCKS, LENGTH//width+1))[:, k]
    timer = np.array([1, 1, -1, 1, -1, -1, 1, -1])[k % 8]
    sine = np.sqrt(2)*np.cos(np.pi*(t-origin)/width+rng.uniform(-np.pi, np.pi))
    mid = t+LENGTH//2
    return dict(n=n, signals=signals, bits=bits, delay=lag, width=width, origin=origin,
                mid=mid, phase=phase, timer=timer, smooth=sine, flanks=flanks, cut=cut, off=off)


def mixture(m, kind, a):
    i = m["mid"]
    j = i-m["delay"]
    s = m["signals"][0 if kind == "chaos" else 1]
    repeat = s[..., j]
    if kind == "all_noise":
        repeat = repeat+m["n"][..., j]
    b = 1 if kind == "steady" else m[kind] if kind in ("timer", "smooth") else m["bits"]
    return s[..., i]+m["n"][..., i]+a*m["phase"]*b*repeat


@lru_cache(maxsize=15000)
def controls(name, stage, d, w, pol):
    flanks = channels(name, stage)[2]
    return max(measure(z, (d, w, pol))["R"] for z in flanks)


def errors(x, m, stats):
    d, w, p, k = [stats[key] for key in ("delay", "width", "pol", "origin")]
    start = k+max(0, (d-k+w-1)//w)*w
    c = series(x, d, w, p, k)
    predicted = np.real((c-c.mean())*np.exp(-1j*stats["phase"])) > 0
    truth = m["bits"][:, start+w//2+np.arange(c.shape[1])*w] > 0
    count = int((predicted != truth).sum())
    return min(count, truth.size-count), truth.size


def one(name, index, models, kind, a):
    cfg = None
    local, passed = True, True
    missed, total = 0, 0
    record = dict(name=name, trial=index, case=kind, amplitude=a, lag=models[0]["delay"],
                  width=models[0]["width"])
    for stage, m in zip(PARTS, models):
        x = mixture(m, kind, a)
        r = measure(x, cfg)
        if cfg is None:
            cfg = tuple(r[t] for t in ("delay", "width", "pol"))
            exact = cfg[:2] == (m["delay"], m["width"])
            record.update(fit_lag=cfg[0], fit_width=cfg[1], pol=cfg[2], exact=exact)
        record[stage] = r["R"]
        power = np.mean(abs(x)**2)/np.mean(abs(m["flanks"])**2)
        local &= bool(power >= 1.30 and r["shape"] and r["R"]-controls(name, stage, *cfg) >= .10)
        passed &= bool(r["R"] > m["cut"] and r["R"] >= m["off"])
        if exact and stage != FIT and kind in ("iid", "chaos", "all_noise"):
            e, n = errors(x, m, r)
            missed += e
            total += n
    passed &= local
    recover = exact and passed
    return dict(**record, local=local, passed=passed, recovered=recover,
                errors=missed if recover else 0, bits=total if recover else 0)


def trial(key):
    name, i = key
    models = [model(name, s, i) for s in PARTS]
    return [one(name, i, models, kind, a) for kind, a in CASES]


def totals(df, groups):
    return df.groupby(groups, sort=False, as_index=False).agg(
        trials=("trial", "size"), clock=("exact", "sum"), local=("local", "sum"),
        passed=("passed", "sum"), recovered=("recovered", "sum"),
        errors=("errors", "sum"), bits=("bits", "sum"))


def run():
    jobs = [(name, i) for i in range(TRIALS) for name in TARGETS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = []
        for j, part in enumerate(pool.map(trial, jobs)):
            rows.extend(part)
            if (j+1) % 16 == 0:
                print(j+1, "/", len(jobs), flush=True)
    table = pd.DataFrame(rows)
    save("trials.csv", table)
    result = totals(table, ["case", "amplitude"])
    save("sensitivity.csv", result)
    save("line_sensitivity.csv", totals(table, ["name", "case", "amplitude"]))
    print(result.to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
