"""Conditional blind search after attenuating the two measured series at fixed timestamps."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
import pandas as pd
from predict import HERE, residual, save
from survey import PERIODS, STEP, CHANNELS, STARS, pilots, gate, select, cent, series

SETTINGS = [("binary", d) for d in (.02, .05, .10, .30)]
SETTINGS += [("alternating", .10), ("shift", .30)]


@lru_cache(maxsize=5)
def prepare(kic):
    models = pd.read_csv(HERE/"receivers.csv")
    models = models[(models.kic == kic) & (models.horizon == 2) & models.chosen].set_index("channel")
    specs = [models.loc[key].to_dict() for key in CHANNELS]
    visits = {}
    for stage in "ABC":
        data = series(stage)
        region = slice(4096, None) if stage == "A" else slice(None)
        with np.load(HERE/(stage+"_quality.npz")) as f:
            bad = f[str(kic)][region]
        x = [np.log(data[f"{kic}_{name}"]) for name in CHANNELS]
        if stage == "A":
            train = [pilots(xi[:4096], 2) for xi in x]
        visits[stage] = (data[f"{kic}_time"][region]*86400, bad, [z[region] for z in x])
    return specs, train, visits


def perturb(visit, p, phase, depth, mode, seed):
    t = visit[0]
    valid = np.isfinite(t)
    position = (t[valid]-phase)/p
    pulses = np.rint(position).astype(int)
    # A pulse and an exposure each last one nominal cadence.
    overlap = np.maximum(0., 1-abs(position-pulses)*p/STEP)
    if mode == "alternating":
        labels = pulses % 2
    else:
        messages = np.random.default_rng(seed).integers(2, size=int(np.ptp(pulses))+1)
        labels = messages[pulses-pulses.min()]
    shift = np.zeros(len(t))
    shift[valid] = np.log1p(-depth*overlap*labels)
    return shift


def detect(visit, delta, train, specs):
    t, bad, flux = visit
    z = []
    for x, learn, spec in zip(flux, train, specs, strict=True):
        item = pilots(x+delta, 2)
        err = residual(learn, item, spec)
        z.append(cent(err))
    idx = item[0]
    return (t[idx], np.maximum(*z) < -3, bad[idx], idx)


def trial_set(key):
    kic, mode, depth = key
    specs, train, visits = prepare(kic)
    result = []
    for p in PERIODS:
        for rep in range(4):
            seed = [6824, kic, p, rep]
            phase = np.random.default_rng(seed).uniform(0, p)
            stats = []
            for j, (st, visit) in enumerate(visits.items()):
                start = phase+(p*.25 if j == 2 and mode == "shift" else 0)
                change = perturb(visit, p, start, depth, mode, [*seed, j])
                data = detect(visit, change, train, specs)
                if j == 0:
                    g = select(data)
                stats.append(gate(data, g["period"], g["offset"]))
            ok = all(q is not None and q["passed"] for q in stats)
            exact = bool(ok and g["period"] == p)
            error = abs((g["offset"]-phase+p/2) % p-p/2)
            result.append(dict(kic=kic, mode=mode, depth=depth, period=p, repetition=rep, true_phase=phase,
                               fitted=g["period"], phase=g["offset"], passed=ok, period_ok=exact,
                               aligned=bool(exact and error <= STEP/2)))
    return result


def trials():
    jobs = [(k, mode, d) for k in sorted(STARS) for mode, d in SETTINGS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        frame = pd.DataFrame([row for group in pool.map(trial_set, jobs) for row in group])
    counts = frame.groupby(["kic", "mode", "depth"], as_index=False).agg(
        trials=("passed", "size"), passed=("passed", "sum"), correct=("period_ok", "sum"),
        aligned=("aligned", "sum"))
    return frame, counts


if __name__ == "__main__":
    detail, results = trials()
    save("injections", detail)
    save("sensitivity", results)
    print(results.to_string(index=False))
