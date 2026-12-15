"""Inject a stable nominal period or a deliberately mismatched one into A and B."""
import hashlib
import numpy as np
import pandas as pd
from fold import DURATIONS, HERE, Visit, choose, scan, visits

TRIALS = (("random_phase", 100), ("random_phase", 500), ("random_phase", 2000),
          ("aligned", 2000), ("longer", 2000), ("shuffled", 2000))


def orbit(n, rng):
    """Choose one of two inverse images at each step, conditional on the bit."""
    signs = rng.choice([-1.0, 1.0], size=(2, n-1))
    bits, branches = signs.tolist()
    value = rng.uniform(-1, 1)
    series = [value]
    for b, branch in zip(reversed(bits), reversed(branches)):
        value = branch * (1 - b*value) / 2
        series.append(value)
    return np.array(series[::-1]), signs[0]


def integrate(symbols, duration, start):
    """Integral of a piecewise constant signal over each observed exposure."""
    area = np.r_[0.0, np.cumsum(symbols)]

    def integral(t):
        x = t/duration
        j = np.floor(x).astype(int)
        return duration * (area[j] + symbols[j]*(x-j))

    return integral(start+1) - integral(start)


def inject(visit, tic, stage, m, ppm, mode):
    # The amplitude series uses a common orbit across scenarios at fixed TIC/visit/m.
    rng = np.random.default_rng([904031, int(tic), stage, m])
    duration = m * (1.005 if mode == "longer" else 1.0)
    phase = rng.uniform() * duration
    if mode == "aligned":
        phase = 0.0
    starts = visit.cad - visit.cad[0] + phase
    n = int(np.ceil((visit.cad[-1]-visit.cad[0]+1)/m)) + 3
    x, _ = orbit(n, rng)
    if mode == "shuffled":
        rng.shuffle(x)
    signal = ppm*1e-6 * integrate(x, duration, starts)
    values = visit.values.copy()
    level = np.median(values[:2], axis=1) * np.array([1.0, visit.crowd])
    values[:2] += level[:, None] * signal
    return Visit(visit.cad, values, visit.crowd)


def trial(pair, tic, m, ppm, mode):
    data = dict(TICID=tic, m=m, ppm=ppm, mode=mode)
    duration = None
    for stage, visit in enumerate(pair):
        simulated = inject(visit, tic, stage, m, ppm, mode)
        scores = scan(simulated, DURATIONS if stage == 0 else [duration])
        best = choose(scores, "forward")
        name = "a" if stage == 0 else "b"
        data[name + "_status"] = best["status"]
        data[name + "_score"] = best.get("score")
        if stage == 0:
            duration = data["forecast_m"] = best.get("m")
            if duration is None:
                break
    data["recovered"] = (duration == m and data["a_status"] == "pass"
                         and data.get("b_status") == "pass")
    return data


def selection():
    a, b = visits()
    ids = a.index[(a.crowd >= 0.8) & (b.crowd >= 0.8)]
    return sorted(ids, key=lambda tic: hashlib.sha256(str(tic).encode()).digest())[:24]


def run():
    a, b = visits()
    rows = []
    for i, tic in enumerate(selection()):
        pair = [Visit.read(table.loc[tic]) for table in (a, b)]
        for m in DURATIONS:
            for mode, ppm in TRIALS:
                rows.append(trial(pair, tic, m, ppm, mode))
        if (i+1) % 4 == 0:
            print(f"{i+1} of 24 pairs", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "recovery.csv", index=False, float_format="%.10g")
    print(df.groupby(["mode", "ppm", "m"]).recovered.sum().unstack())


if __name__ == "__main__":
    run()
