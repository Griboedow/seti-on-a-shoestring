"""Evaluate the frozen direction and test blind spacing recovery under measured noise."""
import numpy as np
import pandas as pd

from fit import HERE, SEP, VISITS, analyze, archive, combine, forecast


def assess(y, errors, k):
    early, a = combine(y[:2], errors[:2])
    late, b = combine(y[2:], errors[2:])
    sign = np.sign(early)
    same = (y*sign > 0).all(axis=0)
    agreement = abs(early-late) <= 2*np.hypot(a, b)
    ok = same & (sign*late >= 3*b) & agreement
    return dict(passed=bool(ok[k]), late=late[k], se=b[k], signed=sign[k]*late[k]/b[k],
                agree=agreement[k], same=same[k], direction=int(sign[k]))


def draw(y, sigma):
    # y axes: visit, simulation, fitted spacing. Search the first two anew.
    a, ea = combine(y[:2], sigma[:2, None, :])
    b, eb = combine(y[2:], sigma[2:, None, :])
    choice = np.argmax(abs(a/ea), axis=1)
    sign = np.sign(a)
    ok = ((y*sign > 0).all(axis=0) & (sign*b >= 3*eb) &
          (abs(a-b) <= 2*np.hypot(ea, eb)))
    select = np.arange(len(choice)), choice
    return ok[select], sign[select], choice


def insert(visits, errors):
    n = 2048
    rng = np.random.default_rng(814902)
    records = []
    for k, distance in enumerate(SEP):
        light, dark, baseline, timing = [], [], [], []
        direction = rng.choice([-1, 1], size=n)
        for v in visits:
            flips = rng.choice([-1., 1.], size=(n, v["block"].max()+1))
            profiles = v["templates"][k]@v["responses"].T
            light.append(profiles[0])
            dark.append(profiles[1])
            timing.append(v["timing"]@v["responses"].T)
            noise = v["residual"]*flips[:, v["block"]]
            baseline.append((v["base"]+noise)@v["responses"].T)
        a, b = np.array(light)[:, None, :], np.array(dark)[:, None, :]
        shifted = np.where(direction[None, :, None] > 0, a, b)
        signals = [(str(x), x*shifted) for x in [0., .02, .05, .1, .2]]
        signals += [("symmetric", .05*(a+b)), ("10s", np.array(timing)[:, None, :])]
        for name, signal in signals:
            ok, sign, choice = draw(np.array(baseline)+signal, errors)
            correct = ok & (sign == direction)
            informative = name not in ("symmetric", "10s", "0.0")
            records.append(dict(spacing=distance, pattern=name, trials=n, passed=ok.sum(),
                                direction=correct.sum() if informative else None,
                                exact=(correct & (choice == k)).sum() if informative else None))
    result = pd.DataFrame(records)
    result.to_csv(HERE/"recovery.csv", index=False, float_format="%.12g")
    print(result.groupby("pattern")[["trials", "passed", "direction", "exact"]].sum(min_count=1))


def main():
    variants = [("primary", {}), ("2min", dict(block=2)), ("5min", dict(block=5)),
                ("plus", dict(shift=10)), ("minus", dict(shift=-10)),
                ("cubic", dict(degree=3)), ("resolution", dict(order=96, samples=23)),
                ("july_flare", dict(mask="104")), ("all_masked", dict(mask="all"))]
    selected = pd.read_csv(HERE/"forecast.csv").iloc[0]
    k = SEP.index(selected.spacing)
    tests, measurements = [], []
    with archive() as z:
        for name, extra in variants:
            parts, contexts = zip(*(analyze(z, v, **extra) for v in VISITS))
            combined = pd.concat(parts, ignore_index=True)
            data = combined.estimated.to_numpy().reshape(4, 4)
            errors = combined.sigma.to_numpy().reshape(4, 4)
            if name == "primary":
                prediction = forecast(combined.iloc[:8])
                assert prediction.to_csv(index=False, float_format="%.13g") == (HERE/"forecast.csv").read_text()
                combined.iloc[8:].to_csv(HERE/"late.csv", index=False, float_format="%.13g")
                print(combined[combined.spacing == selected.spacing][
                    ["visit", "estimated", "sigma", "score", "information", "after_timing"]].to_string(index=False))
                insert(contexts, errors)
            result = assess(data, errors, k)
            # Other models must retain the original sign as well.
            result["passed"] &= result["direction"] == selected.direction
            result["signed"] *= selected.direction*result["direction"]
            tests.append(dict(method=name, early=combine(data[:2], errors[:2])[0][k], **result))
            measurements.append(combined.assign(method=name))
    df = pd.DataFrame(tests)
    print(df.to_string(index=False))
    df.to_csv(HERE/"transfer.csv", index=False, float_format="%.12g")
    pd.concat(measurements).to_csv(HERE/"controls.csv", index=False, float_format="%.13g")


if __name__ == "__main__":
    main()
