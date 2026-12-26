"""Test the long-wavelength visit geometry and stress the error assumptions."""
from itertools import permutations
import numpy as np
import pandas as pd

from fit import HERE, VISITS, archive
from spectrum import direction, predictions, spectra


N = 4096


def predict(y, sigma, v):
    x = v[..., None, :]
    w = sigma**-2
    mean_x = (w*x).sum(axis=-1, keepdims=True)/w.sum(axis=-1, keepdims=True)
    mean_y = (w*y).sum(axis=-1, keepdims=True)/w.sum(axis=-1, keepdims=True)
    a = (x-mean_x)*w
    slope = (a*(y-mean_y)).sum(axis=-1, keepdims=True)/(a*(x-mean_x)).sum(axis=-1, keepdims=True)
    fit = mean_y+slope*(x-mean_x)
    return fit, (((y-fit)/sigma)**2).sum(axis=-1), (((y-mean_y)/sigma)**2).sum(axis=-1)


def noise(rng, sigma, rho):
    y = rng.normal(size=(N, *sigma.shape))
    if rho:
        for i in range(1, sigma.shape[0]):
            y[:, i] = rho*y[:, i-1]+np.sqrt(1-rho**2)*y[:, i]
    return y*sigma


def simulations(rng, w, early, later, v, rho):
    short, short_error = early
    long, long_error = later
    b = np.array([1., -1., 1., -1.])
    b -= (b@v)*v
    b /= np.mean(b*b)**.5
    pattern = np.sin(2*np.pi*w/.8)[:, None]*b
    null = predict(short, short_error, v)[0]
    full = predict(long, long_error, v)[0]

    def draws(level):
        new = null+noise(rng, short_error, rho)
        trial, _ = direction(new, short_error)
        observed = full + level*pattern + noise(rng, long_error, rho)
        return predict(observed, long_error, trial)[1].sum(axis=-1)

    base = draws(0.)
    limit = np.quantile(base, .99)
    return base, limit, [int((draws(size) > limit).sum()) for size in (50., 100., 200.)]


def run(z, item, idx):
    team, mode = item.team, item.mode
    _, train, short_error = spectra(z, team, mode, False)
    waves, y, error = spectra(z, team, mode, True)
    v = np.array([getattr(item, "v"+visit) for visit in VISITS])
    other = np.array(list(permutations(v)))
    fit, residual, flat = predict(y, error, v)
    ranked = predict(y, error, other)[1].sum(axis=-1)
    assert np.isclose(ranked[0], residual.sum())
    record = dict(team=team, mode=mode, n=len(waves), dof=len(waves)*2,
                  flat=flat.sum(), fitted=residual.sum(), rank=int((ranked <= ranked[0]+1e-8).sum()),
                  smallest=ranked.min(), largest=ranked.max())
    bins = pd.DataFrame(dict(team=team, mode=mode, wavelength=waves, constant=flat, fitted=residual))
    for j, vname in enumerate(VISITS):
        bins["obs"+vname] = y[:, j]
        bins["pred"+vname] = fit[:, j]
        bins["sigma"+vname] = error[:, j]
    for label, rho in [("ind", 0.), ("ar", .4)]:
        rng = np.random.default_rng([34302, idx, int(10*rho)])
        draws, limit, counts = simulations(rng, waves, (train, short_error), (y, error), v, rho)
        record[label+"_p"] = (1+(draws >= residual.sum()).sum())/(N+1)
        record[label+"_threshold"] = limit
        for amplitude, count in zip([50, 100, 200], counts):
            record[label+str(amplitude)] = count
    return record, bins


def main():
    with archive() as z:
        expected = predictions(z)
        assert expected.to_csv(index=False, float_format="%.13g") == (HERE/"direction.csv").read_text()
        data = [run(z, item, i) for i, item in enumerate(expected.itertuples())]
    scores = pd.DataFrame([r for r, f in data])
    scores.to_csv(HERE/"spectral_test.csv", index=False, float_format="%.13g")
    pd.concat([f for r, f in data]).to_csv(HERE/"bins.csv", index=False, float_format="%.13g")
    print(scores[scores["mode"] == "reciprocal"].round(3).to_string(index=False))
    print(scores.groupby("mode")["rank"].agg(["min", "max", lambda x:(x == 1).sum()]))


if __name__ == "__main__":
    main()
