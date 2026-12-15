"""Independent signal generator. The detector never receives the latent parameters."""
import hashlib
import numpy as np
import pandas as pd

from data import HERE, Visit, visits
from detector import TOL, forecast, validate

LAWS = ("skew", "zigzag")
TRIALS = [(law, ppm, "steady") for law in LAWS for ppm in (1000, 3000, 10000)]
TRIALS += [(law, 10000, mode) for law in LAWS for mode in ("drift", "shuffle")]
TRIALS += [("periodic", 10000, "steady")]


def levels(n, law, rng):
    """Uniform orbit magnitudes from inverse branches, with independent data signs."""
    if law == "skew":
        widths, down = [0.37, 0.63], [False, False]
    elif law == "zigzag":
        widths, down = [0.21, 0.52, 0.27], [False, True, False]
    else:
        raise ValueError(law)
    left = np.r_[0, np.cumsum(widths)[:-1]].tolist()
    value = rng.uniform()
    state = [value]
    for j in rng.choice(len(widths), n-1, p=widths).tolist():
        value = left[j] + widths[j]*(1-value if down[j] else value)
        state.append(value)
    return np.array(state[::-1]) * rng.choice([-1.0, 1.0], n)


def integrate(values, edges, cad):
    area = np.r_[0.0, np.cumsum(values*np.diff(edges))]

    def integral(t):
        j = np.searchsorted(edges, t, side="right")-1
        assert j.min() >= 0 and j.max() < len(values)
        return area[j] + (t-edges[j])*values[j]

    return integral(cad+1) - integral(cad)


def simulate(visit, tic, stage, law, ppm, mode):
    # Keep period, phase and underlying orbit fixed across amplitude conditions.
    clock_rng = np.random.default_rng([2896, int(tic)])
    period = clock_rng.uniform(3.25, 9.75) * (1+0.003*stage)
    rng = np.random.default_rng([105177, int(tic), stage])
    phase = rng.uniform()
    end = visit.cad[-1]+1
    if law == "periodic":
        # A smooth asymmetric pulse train with harmonics. Integrate analytically.
        t = 2*np.pi*(visit.cad/period + phase)
        x = np.zeros_like(t)
        for harmonic, weight in [(1, 0.55), (2, 0.30), (3, 0.15)]:
            w = harmonic*2*np.pi/period
            x += weight*(np.sin(harmonic*t+w)-np.sin(harmonic*t))/w
    else:
        n = int(np.ceil(1.002*end/period))+5
        ideal = period*(np.arange(n+1)-phase)
        drift = 0.001 if mode == "drift" else 0
        edges = ideal + 0.5*drift*ideal*(ideal/end-1)
        values = levels(n, law, rng)
        if mode == "shuffle":
            rng.shuffle(values)
        x = integrate(values, edges, visit.cad)
    data = visit.values.copy()
    amplitude = np.median(data[:2], axis=1)*np.array([1.0, visit.crowd])*ppm*1e-6
    data[:2] += amplitude[:, None]*x
    return Visit(visit.cad, data, visit.crowd), period


def trial(pair, tic, law, ppm, mode):
    (a, pa), (b, pb) = [simulate(v, tic, i, law, ppm, mode) for i, v in enumerate(pair)]
    first, fitted = forecast(a)
    second = validate(first, fitted, b, [1573, int(tic)], quick=True)
    correct = bool(all(abs(d.get("period", 0)/p-1) <= TOL for d, p in ((first, pa), (second, pb))))
    return dict(TICID=tic, law=law, peak_ppm=ppm, mode=mode, truth_a=pa, truth_b=pb,
                estimate_a=first.get("period"), estimate_b=second.get("period"),
                a_status=first["status"], b_status=second["status"], form=first.get("form"),
                score_a=first.get("score"), score_b=second.get("score"),
                correct_clock=correct, matched=second.get("matched", False),
                gains_ok=second.get("gains_ok", False), surrogate_ge=second.get("surrogate_ge"),
                passed=second["passed"], recovered=bool(correct and second["passed"]))


def selection(a, b):
    ids = a.index[(a.crowd >= 0.8) & (b.crowd >= 0.8)]
    return sorted(ids, key=lambda tic: hashlib.sha256(str(tic).encode()).digest())[:24]


def run():
    a, b = visits()
    records = []
    for i, tic in enumerate(selection(a, b)):
        pair = [Visit.load(table.loc[tic]) for table in (a, b)]
        records.extend(trial(pair, tic, *config) for config in TRIALS)
        if (i+1) % 4 == 0:
            print(i+1, "of 24 pairs", flush=True)
    df = pd.DataFrame(records)
    df.to_csv(HERE / "recovery.csv", index=False, float_format="%.10g")
    print(df.groupby(["law", "mode", "peak_ppm"])[
        ["correct_clock", "matched", "gains_ok", "passed", "recovered"]].sum().to_string())


if __name__ == "__main__":
    run()
