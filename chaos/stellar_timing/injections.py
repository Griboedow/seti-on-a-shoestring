"""Conditional timing-domain tests. Later stars and epochs never set a grid."""
from dataclasses import replace
import numpy as np
import pandas as pd
from grid import TAU, SC, panel, fit, score, codes
from sources import STARS, HERE, table, pin, PLAN
from fetch import FROZEN

TRIALS = 32
CASES = [("binary", d) for d in (24, 48, 96, 192, 384)]
CASES += [(s, 192) for s in ("changed", "alternating", "sine", "nearest")]
CASES.append(("cadence", SC))


def embed(data, d, mode, stage, rng, *, return_shift=False):
    n = len(data.timing)
    base = data.timing[:, :2].mean(axis=1)
    bits = rng.integers(2, size=n)
    if mode == "alternating":
        bits = data.calendar % 2
    if mode == "cadence":
        # A readout forced onto the instrument clock, retaining its gaps.
        phase = data.phase[:, None]
        times = SC*(np.rint(phase+data.timing/SC)-phase)
        return replace(data, timing=times), bits[data.pairs]
    delta = base.copy()
    offset = .19+(.5 if mode == "changed" and stage == "C" else 0)
    if mode == "sine":
        delta += d*np.sin(TAU*data.calendar/8.7+rng.uniform(-np.pi, np.pi))
    else:
        for first, last in data.starts:
            for i in range(first+1, last):
                natural = (base[i]-delta[i-1])/d-offset
                if mode == "nearest":
                    # No bits. Take the nearest point of either parity.
                    label = np.rint(natural)
                else:
                    label = bits[i]+2*np.rint((natural-bits[i])/2)
                delta[i] = delta[i-1]+d*(label+offset)
        assert np.max(abs(delta-base)) <= d+1e-8
        if mode == "binary":
            idx = data.pairs
            actual = codes(delta[idx]-delta[idx-1], d, TAU*offset)
            assert np.array_equal(actual % 2, bits[idx])
    if return_shift:
        return delta-base
    # Keep the actual split discrepancies and shape offsets. Resample a
    # common error with the scale of the mean of two independent estimates.
    err = (data.timing[:, 0]-data.timing[:, 1])/2
    noise = rng.choice(err, n)*rng.choice([-1, 1], n)
    new = data.timing+(delta-base+noise)[:, None]
    return replace(data, timing=new), bits[data.pairs]


def trials():
    pin("design.json", PLAN)
    pin("lock.json", FROZEN)
    frames = {s: pd.read_csv(HERE/(s+"_cycles.csv")) for s in "ABC"}
    rows = []
    for kic in sorted(STARS):
        data = {s: panel(f, kic) for s, f in frames.items()}
        for mode, step in CASES:
            passed = near = nbits = wrong = fits = 0
            count = 1 if mode == "cadence" else TRIALS
            for repetition in range(count):
                rng = np.random.default_rng([90217, kic, repetition])
                stages = [embed(data[s], step, mode, s, rng) for s in "ABC"]
                d, theta = fit(stages[0][0])
                correct = abs(d/step-1) <= .05
                fits += int(correct)
                if not all(score(q, d, theta)["passed"] for q, _ in stages):
                    continue
                passed += 1
                near += int(correct)
                if mode == "binary":
                    for q, message in stages[1:]:
                        labels = codes(q.intervals()[:, :2].mean(axis=1), d, theta)
                        nbits += len(labels)
                        wrong += int((labels % 2 != message).sum())
            rows.append(dict(kic=kic, mode=mode, spacing_s=step, trials=count,
                             fit_near=fits, passed=passed, pass_near=near,
                             validation_bits=nbits, errors=wrong))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    print(table(trials(), "sensitivity").to_string(index=False))
