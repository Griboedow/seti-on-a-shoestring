"""Add balanced words to the measured two-band B0329+54 sequences."""
from order import HERE, MASK, sample, counts, fit, score, np, pd
from injections import waveform


def trials():
    tables = [pd.read_csv(HERE/(v+"_pulses.csv")) for v in "ABC"]
    rows = []
    for key in ["energy", "contrast"]:
        series = [sample(d[d.source == "B0329+54"], key) for d in tables]
        for clock in ["stream", "frame"]:
            for mode, amp in [("signal", 1), ("signal", 3), ("signal", 6),
                              ("changed", 6), ("common", 6)]:
                hits, exact = 0, 0
                for index, mask in enumerate(MASK):
                    rng = np.random.default_rng([542, index])
                    accepted = True
                    for j, x in enumerate(series):
                        selected = ~mask if mode == "changed" and j == 2 else mask
                        a = waveform(selected, x.shape[1]+3, rng, clock, j)
                        offset = int(rng.integers(4))
                        wave = a[offset:offset+x.shape[1]]
                        y = x.copy()
                        scale = np.std(x[:2], axis=1)
                        change = (amp*scale[:, None])*wave
                        y[:2] += change
                        if mode == "common":
                            y[2:] += change
                        h = counts(y, clock)
                        if j == 0:
                            rule = fit(h)
                        accepted &= score(h, rule)["ordered"]
                    hits += int(accepted)
                    exact += int(accepted and index == rule)
                rows.append(dict(observable=key, clock=clock, mode=mode, amplitude=amp,
                                 trials=len(MASK), passed=hits, correct=exact))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    df = trials()
    df.to_csv(HERE/"sensitivity.csv", index=False, lineterminator="\n")
    print(df.to_string(index=False))
