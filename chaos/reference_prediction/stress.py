"""Post-trial controls for prediction cost, fixed slots and signal-dependent noise."""
import numpy as np
import pandas as pd
from predict import (HERE, rows, choose, residual, summary, save, LINEAR, LOCAL)
from laser import source, randomized


def long_ar(seq):
    # All sixteen previous pilots. Compare ordinary and log scale using the
    # identical calibration objective and no peeking at B/C.
    def design(z, n, raw):
        v = np.lib.stride_tricks.sliding_window_view(z, 17)
        if raw:
            v = np.exp(v)
        return np.column_stack((v[:, 16-n:16], np.ones(len(v)))), v[:, -1]
    fits = []
    for n in (1, 2, 4, 8, 12, 16):
        for raw in (False, True):
            x, y = design(seq[0], n, raw)
            coef = np.linalg.lstsq(x, y, rcond=None)[0]
            errors = []
            for part in seq[1:]:
                v, w = design(part, n, raw)
                pred = v@coef
                err = np.log(w)-np.log(np.maximum(pred, 1.e-12)) if raw else w-pred
                errors.append(err)
            bias = np.median(errors[0])
            errors = [e-bias for e in errors]
            fits.append((summary(errors[0])["d10"], ("raw" if raw else "log")+str(n), errors[1:]))
    return min(fits, key=lambda a: a[0])


def assess():
    sections = source()
    rng = np.random.default_rng(8648)
    noise = [rng.normal(0, .01, len(x)) for x in sections]
    observed = [np.log(x)+e for x, e in zip(sections, noise, strict=True)]
    _, model, linear = long_ar(observed)
    # A conventional periodic source. Its 256 sample cycle is unknown but
    # repeats at a shared clock, with the training intensity quantiles.
    table = np.random.default_rng(1391).permutation(np.sort(sections[0])[8::16])
    periodic = [np.tile(np.log(table), len(e)//256)+e for e in noise]
    template = periodic[0].reshape(-1, 256).mean(axis=0)
    train, cal = [rows(x, 1) for x in observed[:2]]
    specs = [choose(train, cal, family) for family in (LINEAR, LOCAL)]
    metrics, bits = [], []
    for j, st in enumerate("BC"):
        err = (periodic[j+2].reshape(-1, 256)-template).ravel()
        metrics.append(dict(stage=st, model="period256", **summary(err)))
        metrics.append(dict(stage=st, model=model, **summary(linear[j])))
        orig = observed[j+2]
        slots = np.arange(16, len(orig), 17)
        data = np.random.default_rng([624, j]).integers(2, size=len(slots))
        for fraction in (.05, .10, .20):
            changed = orig.copy()
            changed[slots] += data*np.log1p(-fraction)
            item = rows(changed, 1)
            use = np.isin(item[0], slots)
            # Consecutive slots are separated by sixteen unchanged pilots.
            assert np.array_equal(item[1][use], rows(orig, 1)[1][use])
            for s in specs:
                e = residual(train, item, s)[use]
                estimate = e < .5*np.log1p(-fraction)
                bits.append(dict(stage=st, model=s["model"], depth=fraction, n=len(slots),
                                 ones=data.sum(), errors=(estimate != data).sum()))
    return pd.DataFrame(metrics), pd.DataFrame(bits)


def photons():
    # A count model independent of the primary fixed log-noise approximation.
    # Condition on the measured host as if it were the incident light curve.
    x = source()
    rng = np.random.default_rng([54281, 0])
    other = [randomized(z, rng)[0] for z in x]
    output = []
    for count in (1000, 10000):
        for label, series in (("laser", x), ("random", other)):
            intensity = [z*count/x[0].mean() for z in series]
            rng = np.random.default_rng([761, count])
            measured = [np.log(rng.poisson(z)+.5) for z in intensity]
            train, cal = [rows(z, 1) for z in measured[:2]]
            fits = [choose(train, cal, family) for family in (LINEAR, LOCAL)]
            for j, stage in enumerate("BC"):
                item = rows(measured[j+2], 1)
                # Reuse actual noisy pilots for the two possible outcomes.
                observed = item[2]
                mean = intensity[j+2][item[0]]
                for fraction in (.05, .10, .20):
                    attenuated = np.log(rng.poisson((1-fraction)*mean)+.5)
                    for family, spec in zip(("linear", "local", "known"), [*fits, None]):
                        pred = np.log(mean) if spec is None else observed-residual(train, item, spec)
                        threshold = pred+.5*np.log1p(-fraction)
                        rate = .5*((observed < threshold).mean()+(attenuated >= threshold).mean())
                        output.append(dict(source=label, mean_counts=count, stage=stage, family=family,
                                           depth=fraction, ber=rate))
    return pd.DataFrame(output)


if __name__ == "__main__":
    metrics, payload = assess()
    extra = photons()
    save("ordinary", metrics)
    save("packets", payload)
    save("photons", extra)
    print(metrics.round(5).to_string(index=False))
    print(payload.to_string(index=False))
    print(extra[extra.depth == .10].round(5).to_string(index=False))
