"""Conditional test on both later visits, with no fitting on those visits."""
import numpy as np
import pandas as pd
from fetch import FROZEN
from grid import TAU, panel, score
from sources import HERE, pin, PLAN, STARS, table

REPS = 999


def surrogates(data, d, theta, rng):
    # This statistic uses only the mean of the disjoint samples. Common
    # rotations of the two spectra commute with their average.
    x = data.intervals()[:, :2].mean(axis=1)
    result = np.zeros(REPS)
    start = 0
    for a, b in data.starts:
        n = b-a-1
        segment = x[start:start+n]
        start += n
        amp = np.fft.rfft(segment)
        phase = rng.uniform(-np.pi, np.pi, (REPS, len(amp)))
        phase[:, np.fft.rfftfreq(n) <= 1/8] = 0
        if n % 2 == 0:
            phase[:, -1] = 0
        z = np.fft.irfft(amp*np.exp(1j*phase), n=n, axis=1)
        np.testing.assert_allclose(abs(np.fft.rfft(z[:2], axis=1)), np.broadcast_to(abs(amp), (2, len(amp))),
                                   rtol=1e-8, atol=1e-8)
        result += np.cos(TAU*z/d-theta).sum(axis=1)
    assert start == len(x)
    return result/len(x)


def evaluate():
    pin("design.json", PLAN)
    pin("lock.json", FROZEN)
    rng = np.random.default_rng(945612)
    frames = {s: pd.read_csv(HERE/(s+"_cycles.csv")) for s in "BC"}
    rules = pd.read_csv(HERE/"forecast.csv").set_index("kic")
    rows, joint, refs = [], [], []
    for kic in sorted(STARS):
        rule = rules.loc[kic]
        d, theta = rule.spacing_s, rule.angle
        values, controls = [], []
        for stage, frame in frames.items():
            data = panel(frame, kic)
            s = score(data, d, theta)
            rows.append(dict(kic=kic, stage=stage, **s))
            values.append(s)
            controls.append(surrogates(data, d, theta, rng))
        fit_score = min(r["projected"] for r in values)
        null = np.minimum(*controls)
        refs.append(null)
        joint.append(dict(kic=kic, min_validation=fit_score, p_cond=(1+(null >= fit_score).sum())/(1+REPS),
                          passes_all=bool(rule.passed and all(r["passed"] for r in values))))
    family = np.max(refs, axis=0)
    for row in joint:
        row["p_family"] = (1+(family >= row["min_validation"]).sum())/(1+REPS)
        row["accepted"] = bool(row["passes_all"] and row["p_family"] <= .01)
    nulls = pd.DataFrame(dict(zip([str(k) for k in sorted(STARS)], refs)))
    nulls["max"] = family
    return {"visits": pd.DataFrame(rows), "results": pd.DataFrame(joint), "controls": nulls}


if __name__ == "__main__":
    for key, frame in evaluate().items():
        table(frame, key)
        if key != "controls":
            print(frame.round(4).to_string(index=False))
