"""One fixed aperture and trial phase for each direction predicted by ZTF."""

import warnings

import numpy as np
from scipy.ndimage import maximum_filter

SLOTS = np.arange(-19, 21)
CORE = np.arange(17, 23)  # frame indices -2 to +3 relative to the left bracket
LOSS = [12, 25]
WIDTH = [30, 200, 600]
N_TRIALS = 192
DURATION = 200.0
PIX = 1.5
NB = 3


def overlap(seconds, duration):
    left = np.maximum(-duration / 2, seconds - DURATION / 2)
    right = np.minimum(duration / 2, seconds + DURATION / 2)
    return np.maximum(0, right - left) / DURATION


def median(a, axis=1):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        return np.nanmedian(a, axis=axis)


def design(t, q, prediction):
    """Trial predictions have the same phase within a 200 s sampling interval."""
    x = (t - prediction) * 86400
    assert np.all(np.isfinite(x)) and np.all(np.diff(x) > 0)
    i = np.clip(np.searchsorted(x, 0.0, side="right") - 1, 0, len(t) - 2)
    phase = -x[i] % DURATION
    if 0 <= -x[i] <= 202:
        phase = -x[i]
    centers = x[:-1] + phase
    centers[i] = 0.0
    idx = np.arange(len(centers))[:, None] + SLOTS
    in_data = (idx >= 0) & (idx < len(x))
    idx = idx.clip(0, len(x) - 1)
    dt = x[idx] - centers[:, None]
    valid = (q[idx] == 0) & in_data
    pair = (
        (centers >= x[:-1])
        & (centers <= x[1:])
        & np.isclose(np.diff(x), DURATION, rtol=0, atol=2.0)
    )
    return {
        "idx": idx,
        "in_data": in_data,
        "dt": dt,
        "valid": valid,
        "pair": pair,
        "phase": phase,
        "zero": i,
    }


def extract(flux, error, x, y, mask=None):
    """Unweighted aperture and a local median of independent sky pixels."""
    if mask is None:
        mask = np.ones(flux.shape[1:], dtype=bool)
    jj, ii = np.indices(mask.shape)
    radius = np.hypot(jj - y, ii - x)
    aperture = (radius <= PIX) & mask
    annulus = (radius >= 3) & (radius <= 5) & mask
    n = aperture.sum()
    if n < 4 or annulus.sum() < 16:
        raise ValueError("incomplete aperture")
    sky = median(flux[:, annulus])
    raw = np.sum(flux[:, aperture].astype(float), axis=1)
    net = raw - n * sky
    # Retain empirical precision when formal uncertainties are absent.
    e = np.where(error[:, aperture] > 0, error[:, aperture], np.nan)
    bg = median(np.where(error[:, annulus] > 0, error[:, annulus], np.nan))
    var = np.nansum(e.astype(float) ** 2, axis=1)
    var += np.pi / 2 * (n * np.nan_to_num(bg)) ** 2 / annulus.sum()
    return net, np.sqrt(var), sky, aperture


def references(flux, error, q, x, y):
    # Select on the median field, never on a drop near a prediction.
    good = np.flatnonzero(q == 0)
    use = good[np.linspace(0, len(good) - 1, min(len(good), 192), dtype=int)]
    image = median(flux[use], axis=0)
    background = median(image, axis=None)
    scatter = 1.4826 * median(abs(image - background), axis=None)
    level = np.where(np.isfinite(image), image, -np.inf)
    peaks = (level == maximum_filter(level, 3)) & (level > background + 3 * scatter)
    ymax, xmax = peaks.shape
    yy, xx = np.indices(peaks.shape)
    peaks &= (
        (xx >= 2) & (yy >= 2) & (xx < xmax - 2) & (yy < ymax - 2) & (np.hypot(xx - x, yy - y) > 4.5)
    )
    result = []
    for j, i in sorted(zip(*np.nonzero(peaks)), key=lambda a: -level[a]):
        if any(np.hypot(i - u, j - v) <= 4.5 for u, v, _, _ in result):
            continue
        try:
            f, e, _, _ = extract(flux, error, i, j)
        except ValueError:
            continue
        normal = median(f[use], axis=None)
        if normal > 0 and normal > 10 * median(e[use], axis=None):
            result.append((i, j, f, e))
        if len(result) == NB:
            break
    return image, result


def fit(delta, weights, variance, baseline_error):
    """Weighted amplitude with common uncertainty of the two-side baseline."""
    valid = np.isfinite(delta) & (variance > 0) & (weights > 0)
    wc = np.where(valid, weights / variance, 0.0)
    denom = np.sum(wc * weights, axis=1)
    a = wc / denom[:, None]
    uncertainty = np.sqrt(1 / denom + (baseline_error * np.sum(a, axis=1)) ** 2)
    amplitude = np.sum(a * np.nan_to_num(delta), axis=1)
    return amplitude, uncertainty, a


def series(f, e, g):
    """Fit the box against robust local baselines at all offset predictions."""
    current = f[g["idx"]]
    formal = e[g["idx"]]
    dt = g["dt"]
    valid = g["valid"] & np.isfinite(current) & np.isfinite(formal)
    past = valid & (dt >= -3600) & (dt <= -600)
    future = valid & (dt >= 600) & (dt <= 3600)
    n1, n2 = past.sum(axis=1), future.sum(axis=1)
    left, right = [median(np.where(side, current, np.nan)) for side in (past, future)]
    normal = 0.5 * (left + right)
    residual = np.where(
        past, current - left[:, None], np.where(future, current - right[:, None], np.nan)
    )
    mad = 1.4826 * median(abs(residual))
    local = np.maximum(mad, median(np.where(past | future, formal, np.nan)))
    b_err = local * np.sqrt(np.pi / 8 * (1 / n1.clip(1) + 1 / n2.clip(1)))
    noise = np.maximum(mad[:, None], formal[:, CORE])
    delta = normal[:, None] - current[:, CORE]
    frac = overlap(dt[:, CORE], 600) * valid[:, CORE]
    coverage = np.sum(frac, axis=1) / 3.0
    with np.errstate(divide="ignore", invalid="ignore"):
        amp, err, coef = fit(delta, frac, noise**2, b_err)
        pair_err = np.hypot(noise[:, 2:4], b_err[:, None])
        z_pair = delta[:, 2:4] / pair_err
        z = amp / err
        score = np.minimum(z, 2 * np.min(z_pair, axis=1))
        depth = amp / normal
    bracket = g["pair"] & valid[:, 19] & valid[:, 20]
    ok = (
        bracket
        & (coverage >= 0.95)
        & (n1 >= 8)
        & (n2 >= 8)
        & (normal > 0)
        & (err > 0)
        & np.isfinite(score)
    )
    return {
        "ok": ok,
        "bracket": bracket,
        "n1": n1,
        "n2": n2,
        "coverage": coverage,
        "left": left,
        "right": right,
        "z_pair": z_pair,
        "z": z,
        "score": score,
        "depth": depth,
        "normal": normal,
        "amp": amp,
        "err": err,
        "pair_err": pair_err,
        "coef": coef,
        "mad": mad,
        "b_err": b_err,
        "past": past,
        "future": future,
    }


def difference(flux, sky, g, t, trial, x, y):
    """Local reference minus observed field, in fitted e-/s per pixel."""
    yi, xi = np.indices(flux.shape[1:])
    use = (abs(xi - round(x)) <= 4) & (abs(yi - round(y)) <= 4)
    pix = flux[:, use].astype(float) - sky[:, None]
    pad = pix[g["idx"][trial]]
    ref = []
    for side in ("past", "future"):
        ref.append(median(np.where(t[side][trial, :, None], pad, np.nan)))
    diff = (ref[0] + ref[1])[:, None, :] / 2 - pad[:, CORE]
    coef = t["coef"][trial, :, None]
    # Reference frames with missing data in the wings contribute no evidence.
    d = np.nansum(coef * diff, axis=1)
    return xi[use] - x, yi[use] - y, d


def centroid(x, y, diff):
    """Use the half-height core of the strongest deficit within 3 pixels."""
    within = np.hypot(x, y) <= 3
    d = np.where(within, diff, -np.inf)
    peak = np.argmax(d, axis=1)
    value = np.max(d, axis=1)
    near = np.hypot(x - x[peak, None], y - y[peak, None]) <= 1.5
    positive = np.where((d >= 0.5 * value[:, None]) & near & (d > 0), d, 0.0)
    with np.errstate(invalid="ignore"):
        a, b = positive @ x / positive.sum(axis=1), positive @ y / positive.sum(axis=1)
    return a, b


def assess(m, nom, family):
    """Score the original epoch, offset controls and finite-duration injections."""
    x, y = float(m["x"]), float(m["y"])
    t, q, flux, error = (m[k] for k in ("time", "quality", "flux", "error"))
    g = design(t, q, nom.btjd)
    i = g["zero"]
    net, formal, sky, ap = extract(flux, error, x, y)
    target = series(net, formal, g)
    image, refs = references(flux, error, q, x, y)
    comp = []
    for u, v, f, e in refs:
        fit_ref = series(f, e, g)
        comp.append(np.where(fit_ref["ok"], fit_ref["z"], np.nan))
    comp = np.asarray(comp) if comp else np.empty((0, len(t) - 1))
    flat = (np.isfinite(comp).sum(axis=0) >= 2) & ~(np.abs(comp) >= 3.0).any(axis=0)
    possible = np.flatnonzero(target["ok"])
    supported = target["ok"][i]
    offsets = possible[abs(possible - i) > 20]
    rng = np.random.default_rng(140203 + int(nom.rank))
    attempts = np.sort(rng.choice(offsets, size=min(len(offsets), N_TRIALS), replace=False))
    controls = np.sort(target["score"][possible])
    total = len(controls)
    rank_limit = 0.05 / max(family, 1)

    def above(values):
        return total - np.searchsorted(controls, values, side="left")

    def test(raw, depth, center, ref_ok, rank):
        before = (raw >= 5.0) & (depth >= 0.35 * nom.loss)
        after = before & ref_ok & (np.hypot(*center) <= 1) & (rank <= rank_limit * total)
        return before, after

    predictions = np.r_[i, attempts].astype(int)
    dx, dy, diff = difference(flux, sky, g, target, predictions, x, y)
    cx, cy = centroid(dx, dy, diff[:1])
    fit_center = float(np.hypot(cx[0], cy[0]))
    n_above = int(above(target["score"][i])) if supported else -1
    temporal, confirmed = test(
        target["score"][i], target["depth"][i], (cx[0], cy[0]), flat[i], n_above
    )
    fields = [
        "ok",
        "bracket",
        "n1",
        "n2",
        "coverage",
        "left",
        "right",
        "z",
        "score",
        "depth",
        "normal",
        "amp",
        "err",
        "mad",
        "b_err",
    ]
    results = {
        "rank": nom.rank,
        "nframe": len(t),
        "ngood": int(np.sum(q == 0)),
        "phase": g["phase"],
        "x": x,
        "y": y,
        "nap": int(ap.sum()),
        "ncomp": len(refs),
        "comparison_ok": bool(flat[i]),
        "supported_offsets": total,
        "above": n_above,
        "rank_limit": rank_limit,
        "trial_min": controls[0] if total else np.nan,
        "trial_max": controls[-1] if total else np.nan,
    }
    for k in fields:
        results[k] = target[k][i] if supported or k in fields[:5] else np.nan
    results.update(
        dt1=g["dt"][i, 19],
        dt2=g["dt"][i, 20],
        z1=target["z_pair"][i, 0] if supported else np.nan,
        z2=target["z_pair"][i, 1] if supported else np.nan,
        centroid=fit_center if supported else np.nan,
        temporal=bool(supported and temporal),
        confirmed=bool(supported and confirmed),
        control_pass=int(np.sum(controls >= 5.0)),
        control_bright=int(
            np.sum(
                (target["z"][possible] <= -5.0)
                & (np.max(target["z_pair"][possible], axis=1) <= -2.5)
            )
        ),
    )
    for j in range(NB):
        results[f"comp{j + 1}"] = comp[j, i] if j < len(comp) and supported else np.nan

    # Synthetic dimming is a fraction of *measured aperture light*. Its
    # spatial footprint is an idealized Gaussian sampled at pixel centers.
    psf = np.exp(-(dx**2 + dy**2) / (2 * 0.75**2))
    psf /= psf[np.hypot(dx, dy) <= PIX].sum()
    b = attempts
    amp = target["amp"][b]
    normal = target["normal"][b]
    coefficient = target["coef"][b]
    records = []
    for duration in WIDTH:
        window = overlap(g["dt"][b][:, CORE], duration)
        gain = np.sum(coefficient * window, axis=1)
        for loss in LOSS:
            drop = normal * (loss / 100)
            recovered = amp + gain * drop
            z = recovered / target["err"][b]
            z_pair = target["z_pair"][b] + drop[:, None] * window[:, 2:4] / target["pair_err"][b]
            values = np.minimum(z, 2 * np.min(z_pair, axis=1))
            center = centroid(dx, dy, diff[1:] + (gain * drop)[:, None] * psf)
            # Replace the score at the injected center in the rank reference.
            position = 1 + above(values) - (target["score"][b] >= values)
            pre, hit = test(values, recovered / normal, center, flat[b], position)
            records.append(
                {
                    "rank": nom.rank,
                    "duration": duration,
                    "loss": loss,
                    "n": len(b),
                    "flat": int(flat[b].sum()),
                    "significant": int((values >= 5).sum()),
                    "temporal": int(pre.sum()),
                    "recovered": int(hit.sum()),
                }
            )
    indices = g["idx"][i]
    clip = {
        "time": t[indices],
        "quality": q[indices],
        "in_data": g["in_data"][i],
        "net": net[indices],
        "formal": formal[indices],
        "diff": diff[0],
        "dx": dx,
        "dy": dy,
        "net_ref": np.array([f[indices] for _, _, f, _ in refs]),
        "err_ref": np.array([e[indices] for _, _, _, e in refs]),
        "xy_ref": np.array([(u, v) for u, v, _, _ in refs]),
        "image": image,
        # Store sorted trial scores in 0.001 bins for a compact rank audit.
        "scores": np.rint(controls.clip(-32, 32) * 1000).astype("i2"),
    }
    return results, records, clip
