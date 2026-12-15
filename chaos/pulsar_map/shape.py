"""Post-search simulation. Test the shape of the map residual on fresh innovations."""
import json
import numpy as np
import pandas as pd
from measure import HERE, MULT, summary, evaluate


def compare():
    ref = json.loads((HERE/"forecast.json").read_text())
    x = np.stack([np.load(HERE/(v+"_noise.npy")) for v in "GHI"]).astype(complex)
    g = np.repeat(MULT, 16)
    rng = np.random.default_rng(41721)
    start = rng.uniform(-np.pi, np.pi, (3, 2, 64))
    pattern = np.array([1, 1, -1, 1, -1, -1, 1, -1])
    ix = np.arange(30)[None, :, None]+rng.integers(8, size=(3, 1, 64))
    cases = {"binary": rng.choice([-1, 1], (3, 30, 64))*np.pi/4,
             "narrow": rng.normal(0, .05, (3, 30, 64)),
             "matched_rms": rng.normal(0, np.pi/4, (3, 30, 64)),
             "timer": pattern[ix % 8]*np.pi/4}
    rows = []
    for case, innovation in cases.items():
        d = np.empty((3, 31, 64))
        d[:, 0] = start[:, 1]
        for k in range(30):
            d[:, k+1] = (g*d[:, k]+.71+innovation[:, k]) % (2*np.pi)
        phase = np.concatenate((start[:, :1], d), axis=1).cumsum(axis=1)
        for amp in (4, 8, 16):
            y = x.copy()
            y[:, 0] += amp*np.array(ref["rms"])*np.exp(1j*phase)
            a, b, c = [summary(block) for block in y]
            candidates = np.where(a["eligible"], a["strength"], -np.inf)
            choice = candidates.argmax(axis=1)
            key = np.arange(64), choice
            theta = a["angle"][key]
            exact = (candidates[key] > ref["rival"]) & (MULT[choice] == g)
            for s in (a, b, c):
                exact &= evaluate(s, theta[:, None])["passed"][key]
            field = y[1:, 0]
            dif = np.angle(field[:, 1:]*np.conj(field[:, :-1]))
            residual = dif[:, 1:]-MULT[choice]*dif[:, :-1]-theta
            harmonic = np.cos(4*residual).mean(axis=1)
            plus = (np.sin(residual) > 0).mean(axis=1)
            both = ((harmonic < -.20) & (plus >= .2) & (plus <= .8)).all(axis=0)
            rows.append(dict(case=case, amplitude=amp, trials=len(g), original=int(exact.sum()),
                             with_shape=int((exact & both).sum())))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    results = compare()
    results.to_csv(HERE/"shape.csv", index=False, lineterminator="\n")
    print(results.to_string(index=False))
