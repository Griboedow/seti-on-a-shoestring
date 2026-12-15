"""Single-bin synthetic controls on the independently reacquired gate."""
from second import (HERE, T, NEW, FROZEN, COARSE, lock, np, pd, json,
                    load, longitude, predict, select)
from field import metrics

TRIALS = 64
SETTINGS = [("stable", n) for n in (.5, 1, 2, 4)]
SETTINGS += [("common", 4), ("changed", 4), ("random", 4)]


def instantiate():
    lock("D", FROZEN)
    rule = json.loads((HERE/"second_forecast.json").read_text())
    original = rule["primary"]
    assert original["admitted"]
    use = np.flatnonzero(np.repeat(~np.isin(COARSE, rule["excluded"]), T))
    rng = np.random.default_rng(95461)
    bins = rng.choice(use[use != original["bin"]], size=TRIALS, replace=False)
    obs = []
    for st in NEW:
        x = load(st, longitude())
        obs.append(x[:, :, bins].astype(complex))
        if st == "D":
            assert select(x)["primary"]["bin"] == original["bin"]
            rms = np.sqrt((abs(x[1])**2).reshape(32, -1, T).mean(axis=(0, 2), dtype=float))[bins//T]
    return np.stack(obs), rms, bins, original["lead"]


def experiment(obs, rms, bins, rival):
    rng = np.random.default_rng(1337)
    a = rng.uniform(-np.pi, np.pi, TRIALS)
    p0 = rng.uniform(-np.pi, np.pi, (3, 1, TRIALS))
    rows = []
    for case, amp in SETTINGS:
        phase = p0+np.arange(32)[None, :, None]*a
        if case == "changed":
            phase[2] += np.pi*np.arange(32)[:, None]
        if case == "random":
            phase = rng.uniform(-np.pi, np.pi, phase.shape)
        tone = amp*rms*np.exp(1j*phase)
        y = obs.copy()
        y[:, 0] += tone
        if case == "common":
            y[:, 1] += tone
        ratio, on, off = metrics(y[0])
        wins = (ratio >= 2) & (abs(on)-abs(off) > rival)
        passes = np.stack([predict(z, np.angle(on))["passed"] for z in y])
        rows.append(dict(case=case, amplitude=amp, trials=len(bins), selected=int(wins.sum()),
                         recovered=int((wins & passes.all(axis=0)).sum())))
    return pd.DataFrame(rows)


def run():
    data = instantiate()
    results = experiment(*data)
    results.to_csv(HERE/"sensitivity.csv", index=False, lineterminator="\n")
    print(results)


if __name__ == "__main__":
    run()
