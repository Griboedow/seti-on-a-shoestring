"""Conditional map recovery and decision errors on the two validation blocks."""
import json
import numpy as np
import pandas as pd
from measure import HERE, MULT, summary, evaluate

SETTINGS = [("binary", amp) for amp in (2, 4, 8, 16)]
SETTINGS += [(case, 8) for case in ("jitter", "changed", "carrier", "random", "common")]


def experiment():
    ref = json.loads((HERE/"forecast.json").read_text())
    x = np.stack([np.load(HERE/(v+"_noise.npy")) for v in "GHI"]).astype(complex)
    assert x.shape == (3, 2, 32, 64)
    g = np.repeat(MULT, 16)
    rng = np.random.default_rng(86434)
    bits = rng.integers(2, size=(3, 30, 64))
    start = rng.uniform(-np.pi, np.pi, (3, 2, 64))
    results = []
    for case, amplitude in SETTINGS:
        changes = (2*bits-1)*(np.pi/4)
        if case == "changed":
            changes[2] += np.pi
        if case == "jitter":
            changes = rng.normal(0, .05, bits.shape)
        d = np.empty((3, 31, 64))
        d[:, 0] = start[:, 1]
        for k in range(30):
            d[:, k+1] = (g*d[:, k]+.71+changes[:, k]) % (2*np.pi)
        if case == "carrier":
            d[:] = .71
        if case == "random":
            d = rng.uniform(-np.pi, np.pi, d.shape)
        phase = np.concatenate((start[:, :1], d), axis=1).cumsum(axis=1)
        tone = amplitude*np.array(ref["rms"])*np.exp(1j*phase)
        y = x.copy()
        y[:, 0] += tone
        if case == "common":
            y[:, 1] += tone
        # Each trial changes just one bin, never the original winner.
        test = [summary(block) for block in y]
        s = test[0]
        value = np.where(s["eligible"], s["strength"], -np.inf)
        index = value.argmax(axis=1)
        ix = (np.arange(64), index)
        wins = value[ix] > ref["rival"]
        theta = s["angle"][ix]
        passes = wins.copy()
        for stats in test:
            passes &= evaluate(stats, theta[:, None])["passed"][ix]
        exact = passes & (MULT[index] == g)
        total = errors = 0
        if case == "binary":
            signal = y[1:, 0]
            dif = np.angle(signal[:, 1:]*np.conj(signal[:, :-1]))
            decode = np.sin(dif[:, 1:]-g*dif[:, :-1]-theta) > 0
            errors = int((decode != bits[1:])[:, :, exact].sum())
            total = int(60*exact.sum())
        results.append(dict(case=case, amplitude=amplitude, trials=64, selected=int(wins.sum()),
                            passed=int(passes.sum()), exact=int(exact.sum()), bits=total, errors=errors))
    return pd.DataFrame(results)


if __name__ == "__main__":
    result = experiment()
    print(result.to_string(index=False))
    result.to_csv(HERE/"sensitivity.csv", index=False, lineterminator="\n")
