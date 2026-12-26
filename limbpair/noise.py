"""Carry the published Matérn noise model through the white-light opacity test."""
import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular

from fit import HERE, SEP, VISITS, analyze, archive, load, model
from transfer import draw


N = 50000
FMT = "%.11g"


def parameters(z, visit):
    folder = ("TRAPPIST-1e-GTO-2025-main/espinoza+2025/figure1/lightcurves/"
              f"GPcelerite-white-light-Matern-quadratic-{visit}/")
    rows = z.read(folder+"posteriors.dat").decode().splitlines()
    medians = {line.split()[0]: float(line.split()[1])
               for line in rows if line.strip() and not line.startswith("#")}
    return medians["GP_sigma_"+visit], medians["GP_rho_"+visit]*1440


def generalized(t, dt, params, templates, lower):
    """Fit the leading and trailing losses as two separate columns by whitened QR."""
    transit = lambda x: model(x, dt, params)
    m = transit(t)
    raw = [(t/50)**i for i in range(3)]
    raw += [m, transit(t+.01)-transit(t-.01),
            transit(t*1.001)-transit(t*.999), t*m]
    responses = []
    for ahead, behind in templates:
        x = np.column_stack(raw+[ahead, behind])
        white = solve_triangular(lower, x, lower=True)
        scale = np.linalg.norm(white, axis=0)
        q, r = np.linalg.qr(white/scale)
        beta = solve_triangular(r, q.T)/scale[:, None]
        w = solve_triangular(lower.T, beta[-2]-beta[-1])
        np.testing.assert_allclose(w@x, np.r_[np.zeros(len(raw)), 1., -1.], atol=1e-8)
        responses.append(w)
    return np.array(responses)


def experiment(z, visit):
    frame, state = analyze(z, visit)
    t, y, error, dt, p = load(z, visit)
    amp, rho = parameters(z, visit)
    assert amp > 0 and rho > 0
    d = np.sqrt(3)*np.abs(t[:, None]-t[None, :])/rho
    kernel = amp**2*(1+d)*np.exp(-d)
    cov = np.diag(error**2)+kernel
    lower = np.linalg.cholesky(cov)
    original, templates = state["responses"], state["templates"]
    check = generalized(t, dt, p, templates, np.diag(error))
    np.testing.assert_allclose(check@y, frame.estimated, atol=1e-10)
    np.testing.assert_allclose(check, original, atol=1e-7)
    np.testing.assert_allclose(np.linalg.norm(check*error, axis=1), frame.formal)
    revised = generalized(t, dt, p, templates, lower)
    # Stack both fits so that every comparison sees the same noise realization.
    both = np.vstack([original, revised])
    joint = both@cov@both.T
    f = np.linalg.cholesky(joint)
    np.testing.assert_allclose(f@f.T, (both@lower)@(both@lower).T, atol=1e-12)
    full, gls = np.split(np.sqrt(np.diag(joint)), 2)
    assert np.all(gls <= full+1e-12)
    half = np.sqrt(.75*frame.formal.to_numpy()**2+.25*full**2)
    data = frame[["visit", "spacing", "estimated", "formal", "sigma"]].copy()
    data["amp_ppm"], data["rho_min"] = amp*1e6, rho
    data["half"], data["propagated"] = half, full
    data["gls_estimate"], data["gls_sigma"] = revised@y, gls
    # For each true spacing and side, map the injected patch to all eight estimates.
    signals = templates@both.T
    for block in np.split(signals, 2, axis=2):
        np.testing.assert_allclose(np.diag(block[:, 0]), np.ones(len(SEP)))
        np.testing.assert_allclose(np.diag(block[:, 1]), -np.ones(len(SEP)))
    return data, f, signals


def compare(table):
    """Keep the original chosen distance and direction in observed comparisons."""
    frozen = pd.read_csv(HERE/"forecast.csv").iloc[0]
    assert frozen.spacing == 6 and frozen.direction == -1
    rows = []
    methods = [("primary", "sigma", "sigma"),
               ("half_amplitude", "sigma", "half"),
               ("propagated", "sigma", "propagated"),
               ("reweighted", "propagated", "propagated"),
               ("gls", "gls_sigma", "gls_sigma")]
    for pair, visits in [("selection", VISITS[:2]), ("validation", VISITS[2:])]:
        group = table[table.visit.isin(visits) & (table.spacing == frozen.spacing)]
        assert len(group) == 2
        for method, weights, errors in methods:
            x = group["gls_estimate" if method == "gls" else "estimated"].to_numpy()
            w = group[weights].to_numpy()**-2
            w /= w.sum()
            err = np.linalg.norm(w*group[errors].to_numpy())
            value = w@x
            rows.append(dict(pair=pair, method=method, estimate=value, sigma=err,
                             signed=frozen.direction*value/err,
                             both_match=bool((frozen.direction*x > 0).all())))
    return pd.DataFrame(rows)


def trials(table, factors, signals):
    rng = np.random.default_rng(4330184)
    rows = []
    m = len(SEP)
    for k, distance in enumerate(SEP):
        side = rng.integers(0, 2, size=N)
        truth = 1-2*side
        noise = rng.normal(size=(len(VISITS), N, 2*m))@factors.transpose(0, 2, 1)
        signal = np.array([s[k, side] for s in signals])
        for strength in [0., .02, .05, .1, .2]:
            full = noise+strength*signal
            for method, label in [("fixed", "sigma"), ("reweighted", "propagated"),
                                  ("gls", "gls_sigma")]:
                values = full[:, :, m:] if method == "gls" else full[:, :, :m]
                errors = table[label].to_numpy().reshape(len(VISITS), m)
                passed, sign, choice = draw(values, errors)
                exact = int((passed & (choice == k) & (sign == truth)).sum()) if strength else None
                rows.append(dict(spacing=distance, method=method, opacity=strength, trials=N,
                                 passed=int(passed.sum()), exact=exact))
    return pd.DataFrame(rows)


def main():
    with archive() as z:
        frames, factors, signals = zip(*(experiment(z, visit) for visit in VISITS))
    table = pd.concat(frames, ignore_index=True)
    observed = compare(table)
    simulated = trials(table, np.array(factors), signals)
    print(observed.to_string(index=False))
    print(simulated.groupby(["method", "opacity"])[["trials", "passed", "exact"]].sum(min_count=1))
    for name, result in [("noise", table), ("noise_pairs", observed), ("noise_trials", simulated)]:
        result.to_csv(HERE/(name+".csv"), index=False, float_format=FMT)


if __name__ == "__main__":
    main()
