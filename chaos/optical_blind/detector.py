"""Blind clock acquisition, conditional mean estimation and out-of-visit scoring."""
import numpy as np
from scipy.fft import next_fast_len, rfft, irfft
from scipy.stats import rankdata

BLOCK = 64
BINS = 16
POWER = 20.0
GAIN = 0.025
TOL = 0.005


def clock(visit):
    # An exposure is [cad, cad + 1]. Differences are located at the common edge.
    ok = np.diff(visit.cad) == 1
    if ok.sum() < 2048:
        return None
    t = visit.cad[1:][ok]
    d = np.diff(visit.values, axis=1)[:, ok]**2
    d = np.minimum(d, np.quantile(d, 0.98, axis=1, keepdims=True))
    d -= d.mean(axis=1, keepdims=True)
    norm = (d*d).sum(axis=1)
    if np.any(norm <= 0):
        return None
    n = next_fast_len(8*(int(t[-1])+1), real=True)
    grid = np.zeros(t[-1]+1)
    grid[t] = d[0]
    powers = np.abs(rfft(grid, n))**2
    lo, hi = int(np.ceil(n/12)), int(np.floor(n/2.5))
    i = lo + int(powers[lo:hi+1].argmax())
    l, c, r = powers[i-1:i+2]
    denom = l - 2*c + r
    delta = np.clip((l-r)/(2*denom), -0.5, 0.5) if denom < 0 else 0
    f = float(np.clip((i+delta)/n, 1/12, 1/2.5))
    z = (d * np.exp(-2j*np.pi*f*t)).sum(axis=1)
    pdc, sap, sky = np.abs(z)**2 / norm
    phase = (-np.angle(z[0])/(2*np.pi)) % 1
    return dict(period=1/f, phase=phase, pdc_power=pdc, sap_power=sap,
                sky_power=sky, clock_ok=bool(min(pdc, sap) >= POWER and sky < min(pdc, sap)/2))


def levels(visit, timing):
    period = timing["period"]
    # Each block starts and ends at the fitted boundaries. Require intact sampling
    # even across discarded edge-straddling exposures inside a retained block.
    count = int(np.floor((visit.cad[-1]+1)/period - timing["phase"])) // BLOCK
    edges = period*(np.arange(count*BLOCK+1) + timing["phase"])
    lo = np.ceil(edges[:-1]).astype(int).reshape(count, BLOCK)
    hi = np.floor(edges[1:]).astype(int).reshape(count, BLOCK)
    start = np.searchsorted(visit.cad, lo[:, 0])
    stop = np.searchsorted(visit.cad, hi[:, -1])
    keep = (stop - start == hi[:, -1] - lo[:, 0]) & (hi > lo).all(axis=1)
    lo, hi = lo[keep], hi[keep]
    ix = np.searchsorted(visit.cad, lo)
    # Remove the large DC level before cumulative summation.
    data = visit.values - visit.values.mean(axis=1, keepdims=True)
    sums = np.column_stack((np.zeros(3), np.cumsum(data, axis=1)))
    y = (sums[:, ix + hi-lo] - sums[:, ix])/(hi-lo)
    t = np.arange(BLOCK) - (BLOCK-1)/2
    y -= y.mean(axis=2, keepdims=True)
    y -= ((y*t).sum(axis=2, keepdims=True) / (t*t).sum()) * t
    return y


def acquire(visit):
    if visit is None or not visit.crowd >= 0.8:
        return dict(status="crowded"), None
    timing = clock(visit)
    if timing is None:
        return dict(status="differences"), None
    y = levels(visit, timing)
    timing["blocks"] = y.shape[1]
    timing["status"] = "usable" if y.shape[1] >= 8 else "blocks"
    return timing, y if timing["status"] == "usable" else None


def ranks(y, form):
    x = np.abs(y) if form == "magnitude" else y
    x = x.reshape(3, -1)
    return ((rankdata(x, axis=1, method="average") - 0.5) / x.shape[1]).reshape(y.shape)


def triples(u):
    old, now, target = (a.reshape(-1) for a in (u[:, :-2], u[:, 1:-1], u[:, 2:]))
    x = np.column_stack((np.ones(len(now)), old, now))
    return x, (now*BINS).astype(int), target


def fit(u):
    x, j, y = triples(u)
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    table = np.bincount(j, weights=y-x@beta, minlength=BINS)
    table /= (10+np.bincount(j, minlength=BINS))
    return dict(beta=beta.tolist(), table=table.tolist())


def gain(model, u):
    x, j, y = triples(u)
    linear = x@np.array(model["beta"])
    nonlinear = linear + np.array(model["table"])[j]
    refit = x@np.linalg.lstsq(x, y, rcond=None)[0]
    mse = lambda p: np.mean((y-p)**2)
    variance = y.var()
    if variance <= 0:
        return -1.0
    return float((min(mse(linear), mse(refit)) - mse(nonlinear))/variance)


def models(z):
    return [[fit(u), fit(u[:, ::-1])] for u in z]


def evaluate(fitted, z):
    values = {}
    for label, (forward, reverse), u in zip(("pdc", "sap", "sky"), fitted, z):
        values[label] = gain(forward, u)
        values[label+"_rev"] = gain(reverse, u[:, ::-1])
    for direction, other, label in (("", "_rev", "score"), ("_rev", "", "reverse_score")):
        values[label] = min(values[k+direction] -
                            max(0.0, values[k+other], values["sky"+direction])
                            for k in ("pdc", "sap"))
    return values


def learn(y):
    cut = y.shape[1]//2
    choices = []
    for form in ("signed", "magnitude"):
        trained = models(ranks(y[:, :cut], form))
        measures = evaluate(trained, ranks(y[:, cut:], form))
        strength = measures["pdc"] - max(0.0, measures["pdc_rev"])
        choices.append((strength, form, measures))
    _, form, measures = max(choices, key=lambda a: a[0])
    return dict(form=form, **measures), models(ranks(y, form))


def surrogates(u, rng, n=19):
    """IAAFT within each intact block. Match values exactly and magnitudes approximately."""
    spectrum = np.abs(rfft(u, axis=-1))
    sorted_u = np.sort(u, axis=-1)[None, ...]
    order = np.argsort(rng.random((n, *u.shape)), axis=-1)
    test = np.take_along_axis(sorted_u, order, axis=-1)
    for _ in range(8):
        phases = np.angle(rfft(test, axis=-1))
        approx = irfft(spectrum[None, ...]*np.exp(1j*phases), n=u.shape[1], axis=-1)
        order = np.argsort(np.argsort(approx, axis=-1), axis=-1)
        test = np.take_along_axis(sorted_u, order, axis=-1)
    diff = np.abs(rfft(test, axis=-1))[:, :, 1:] - spectrum[None, :, 1:]
    mismatch = np.sqrt((diff*diff).sum(axis=(1, 2)) / max(1e-20, (spectrum[:, 1:]**2).sum()))
    return test, mismatch


def forecast(visit):
    timing, y = acquire(visit)
    if y is None:
        return timing, None
    summary, fitted = learn(y)
    return {**timing, **summary}, fitted


def validate(a, fitted, visit, seed, quick=False):
    if fitted is None:
        return dict(status="no_forecast", passed=False)
    b, y = acquire(visit)
    if y is None:
        return dict(**b, passed=False)
    z = ranks(y, a["form"])
    b.update(evaluate(fitted, z))
    b["clock_error"] = abs(b["period"]/a["period"]-1)
    b["matched"] = bool(a["clock_ok"] and b["clock_ok"] and b["clock_error"] <= TOL)
    b["gains_ok"] = bool(min(a["score"], b["score"]) >= GAIN)
    b["passed"] = False
    if quick and not (b["matched"] and b["gains_ok"]):
        return b
    samples, errors = surrogates(z[0], np.random.default_rng(seed))
    gains = np.array([gain(fitted[0][0], v) for v in samples])
    b["surrogate_max"] = gains.max()
    b["surrogate_ge"] = int((gains >= b["pdc"]).sum())
    b["spectrum_error"] = np.median(errors)
    b["passed"] = bool(b["matched"] and b["gains_ok"] and b["surrogate_ge"] == 0)
    return b
