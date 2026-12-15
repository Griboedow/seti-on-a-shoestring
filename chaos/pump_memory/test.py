"""Calibrate on the first column of each pair. Test both remaining columns."""
import sys

import numpy as np

from archive import ROOT, PANEL, SETTINGS, pin, table

FROZEN = ["archive.py", "test.py", "protocol.md", "sources.md", "manifest.csv",
          "pilot.npz", "pilot_coverage.csv", "pilot_scores.csv", "pilot_sensitivity.csv"]
FINISHED = ["lock.json", "validation.npz", "validation_coverage.csv",
            "validation_scores.csv", "validation_sensitivity.csv"]
PRE, REF, ON, EARLY, LATE = range(5)


def shape(x):
    return np.c_[x, x.std(1), np.abs(np.diff(x, axis=1)).mean(1), x.max(1), x.min(1)]


def fisher(pair, features=shape, expected=None):
    """Equal class priors, regularized within-class covariance, optional fixed centroids."""
    x, y = map(features, pair)
    a, b = [v.mean(0) for v in (x, y)] if expected is None else expected
    cov = .5*(np.cov(x.T)+np.cov(y.T))
    ridge = max(1e-12, .1*np.trace(cov)/len(cov))
    weight = np.linalg.solve(cov+ridge*np.eye(len(cov)), b-a)

    def evaluate(test):
        lo, hi = [np.sign((features(v)-.5*(a+b))@weight).mean() for v in test]
        return .5+.25*(hi-lo)
    return evaluate


def signed(x):
    return x


def impulse(pair, drive):
    # At a given frequency, both settings use the same fixed input programme.
    # An LTI response scales with its amplitude, even if it rings after offset.
    means = np.stack([x.mean(0) for x in pair])
    g = (drive@means)/(drive@drive)
    expected = drive[:, None]*g
    scaled = fisher(pair, signed, expected)

    def residual(x):
        return shape(x-np.outer(x@g, g)/(g@g))
    return scaled, fisher(pair, residual)


def windows(data, f, col):
    values = [data[f"f{f}_{level}_{col}"].astype(float)/1000 for level in SETTINGS]
    delta = [v-v[:, :, REF:REF+1] for v in values]
    return {name: [v[:, port, which] for v in source]
            for name, source, port, which in [
                ("pre", delta, 1, PRE), ("active", delta, 1, ON),
                ("early", delta, 1, EARLY), ("late", delta, 1, LATE),
                ("monitor", delta, 0, EARLY), ("digital_on", delta, 0, ON),
                ("raw_monitor", values, 0, EARLY), ("raw_reference", values, 1, REF),
                ("raw_early", values, 1, EARLY)]}


def artificial(train, tests, f):
    # Pair two copies of every real late background with an ordinary one-pole decay.
    base = np.concatenate(train["late"])
    centre = base.mean(0)
    sigma = np.sqrt(np.mean((base-centre)**2))
    t = np.arange(1, 5)
    tail = np.exp(-t/2)-np.exp(-(t+1)/2)
    tail /= np.sqrt(np.mean(tail**2))
    for scale in [0., .25, .5, 1., 2.]:
        def copies(x):
            z = np.concatenate(x["late"])-centre
            return [z+multiple*scale*sigma*tail for multiple in (1, 2)]
        model = fisher(copies(train))
        linear = fisher(copies(train), signed)
        for col, test in enumerate(tests, 2):
            pair = copies(test)
            yield dict(khz=f, column=col, rms_ratio=scale, baseline_rms=sigma,
                       shape=model(pair), signed=linear(pair))


def analyze(stage, check=False):
    scores, control = [], []
    with np.load(ROOT/(stage+".npz")) as stored:
        for f in PANEL[stage]:
            train, *tests = [windows(stored, f, k) for k in range(3)]
            models = {key: fisher(pair) for key, pair in train.items()}
            ordinary = fisher(train["early"], signed)
            drive = np.array([x.mean() for x in train["digital_on"]])
            assert 0 < drive[0] < drive[1]
            scale, projected = impulse(train["early"], drive)
            for col, test in enumerate(tests, 2):
                out = {key: model(test[key]) for key, model in models.items()}
                out["linear"] = ordinary(test["early"])
                out["scaled"] = scale(test["early"])
                out["projected"] = projected(test["early"])
                floor = max(.5, *(out[k] for k in ("pre", "late", "monitor", "raw_monitor")))
                gap = out["early"]-floor
                extra = out["early"]-max(out["scaled"], out["linear"])
                passed = out["early"] >= .70 and gap >= .10
                scores.append(dict(khz=f, column=col, n4=len(test["early"][0]),
                                   n8=len(test["early"][1]), drive4=drive[0], drive8=drive[1],
                                   **out, gap=gap, extra=extra, passed=bool(passed),
                                   beyond=bool(passed and extra >= .05 and out["projected"] >= .60)))
            control.extend(artificial(train, tests, f))
    a = table(stage+"_scores", scores, check)
    b = table(stage+"_sensitivity", control, check)
    print(stage, "paired passes", a.groupby("khz")[["passed", "beyond"]].all().sum().to_dict())
    print(a.groupby("khz")[["early", "pre", "late", "monitor", "scaled", "linear",
                            "projected", "gap"]].mean().round(3))
    print(b.groupby("rms_ratio")[["shape", "signed"]].mean().round(3))
    return a, b


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        analyze("pilot")
        pin("lock.json", FROZEN, create=True)
    elif sys.argv[1:] == ["score"]:
        pin("lock.json", FROZEN)
        analyze("validation")
        pin("receipt.json", FINISHED, create=True)
    else:
        sys.exit("Use freeze or score")

