"""Run protocol.md on the Gaia DR4 epoch spectra. Run in this directory."""

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from sources import CA, WAVE, C, check_rvs, gaia, phase, phase_err, tracks

U = np.arange(-300.0, 301.0, 10.0)
GRID = np.arange(-700.0, 701.0, 10.0)
OUT = (np.abs(GRID) >= 350) & (np.abs(GRID) <= 650)
CENTRAL = np.abs(GRID) <= 300
REF_PHASE = 0.95
WIDTH = 25.0
NAMES = [
    "M cos",
    "M sin",
    "Opposite cos",
    "Opposite sin",
    "Opposite mean",
    "Opposite +50 cos",
    "Opposite +50 sin",
    "Opposite +50 mean",
]
TEST = [0, 2, 4, 5, 7]


def sample(flux, p):
    m, _ = tracks(p)
    raw = np.array(
        [
            [
                np.interp(c * (1 + (GRID + r) / C), WAVE, f, left=np.nan, right=np.nan)
                for c in CA
            ]
            for r, f in zip(m, flux)
        ]
    )
    side = raw[:, :, OUT]
    norm = np.nanmedian(side, axis=2)
    good = (np.sum(np.isfinite(side), axis=2) >= 0.5 * OUT.sum()) & (
        np.sum(np.isfinite(raw[:, :, CENTRAL]), axis=2) >= 0.90 * CENTRAL.sum()
    )
    # All selected Gaia spectra in this release are complete over the fit windows.
    if not good.all() or not np.isfinite(raw).all() or np.any(norm <= 0):
        raise ValueError(
            "Coverage has changed since the frozen data release. Inspect before reusing the balanced estimator."
        )
    return raw / norm[:, :, None], norm


def inject(flux, p, norm, k):
    m, w = tracks(p)
    amp = 0.05 * np.cos(2 * np.pi * (p - REF_PHASE))
    vel = (m, w, w + 50)[k]
    new = flux.copy()
    for c, cont in zip(CA, norm.T):
        dv = C * (WAVE[None, :] / c - 1) - vel[:, None]
        new += (amp * cont)[:, None] * np.exp(-0.5 * (dv / WIDTH) ** 2)
    return new


def design(p):
    # N transits by 61 velocities by 8 parameters, common to all three lines.
    m, w = tracks(p)
    angle = 2 * np.pi * (p - REF_PHASE)
    x = []
    for j, dv in enumerate((np.zeros(len(p)), w - m, w + 50 - m)):
        g = np.exp(-0.5 * ((U[None, :] - dv[:, None]) / WIDTH) ** 2)
        x.extend([g * np.cos(angle)[:, None], g * np.sin(angle)[:, None]])
        if j > 0:
            x.append(g)
    return np.stack(x, axis=2)


def weight(groups):
    return 1.0 / np.bincount(groups)[groups]


def detrend(a):
    # Orthogonal subtraction of a separate local intercept and slope per transit.
    return (
        a
        - a.mean(axis=1, keepdims=True)
        - U[None, :, None] * np.einsum("ntk,t->nk", a, U)[:, None, :] / (U @ U)
    )


def proj(a, wt):
    b = detrend(a)
    return b - np.average(b, axis=0, weights=wt)[None, :, :]


def system(p, y, groups):
    wt = weight(groups)
    x = proj(design(p), wt)
    z = proj(y.transpose(0, 2, 1), wt)
    matrices = np.einsum("ntk,ntj,n->kj", x, x, wt)
    rhs = np.einsum("ntk,ntj,n->kj", x, z, wt)
    b_lines = np.linalg.solve(matrices, rhs)
    b = b_lines.mean(axis=1)
    return b, b_lines, x, z.mean(axis=2), wt


def infer(p, y, groups, write=True):
    b, lines, x, z, wt = system(p, y, groups)
    labels = np.unique(groups)
    jack = np.array(
        [system(p[groups != g], y[groups != g], groups[groups != g])[0] for g in labels]
    )
    err = np.std(jack, axis=0) * np.sqrt(len(jack) - 1)
    dense = np.argmax(np.bincount(groups))
    loo = jack[labels.tolist().index(dense)]
    records = pd.DataFrame(
        {
            "parameter": NAMES,
            "estimate": b,
            "jackknife_se": err,
            "without_dense": loo,
            "leave_one_min": jack.min(axis=0),
            "leave_one_max": jack.max(axis=0),
        }
    )
    for c, line in zip(CA, lines.T):
        records["line_" + str(c)] = line
    signs = (
        2
        * np.random.default_rng(1817).integers(
            0, 2, (199999, len(labels)), dtype=np.int8
        )
        - 1
    )
    group_scores = {}
    for j in TEST:
        # Frisch-Waugh-Lovell projection against all other fitted components.
        control = np.delete(x, j, axis=2)
        inv = np.linalg.inv(np.einsum("ntk,ntj,n->kj", control, control, wt))

        def partial(a, inv=inv, control=control):
            coeff = inv @ np.einsum("ntk,nt,n->k", control, a, wt)
            return a - control @ coeff

        reg = partial(x[:, :, j])
        res = partial(z)
        scores = np.bincount(groups, weights=wt * (reg * res).sum(axis=1))[labels]
        group_scores[NAMES[j]] = scores
        assert np.isclose(scores.sum() / np.sum(wt[:, None] * reg**2), b[j])
        obs = scores.sum()
        tol = 1e-12 * np.sum(np.abs(scores))
        tail = (1 + np.sum(signs @ scores >= obs - tol)) / (len(signs) + 1)
        records.loc[j, "one_sided"] = tail
        records.loc[j, "adjusted"] = min(1, 5 * tail)
        records.loc[j, "passes"] = bool(
            5 * tail <= 0.05 and b[j] > 0 and loo[j] > 0 and np.sum(lines[j] > 0) >= 2
        )
    if not write:
        return records
    print(records.round(5).to_string(index=False))
    pd.DataFrame(group_scores, index=labels + 1).to_csv(
        "scores.csv", index_label="group", float_format="%.9g"
    )
    records.to_csv("calcium.csv", index=False, float_format="%.9g")
    return b


def check_velocity(flux, p, groups):
    # Descriptive, independent of the fit. Compare opposite quadratures without
    # shifting individual exposures. Filter the continuum and exclude Ca II.
    m, _ = tracks(p)
    red = m > 100
    blue = m < -100
    win = (
        (WAVE > 847.5)
        & (WAVE < 868.5)
        & (np.abs(WAVE[:, None] - CA) > 1.05).all(axis=1)
    )
    # The outer four samples, missing for some transits, are never used.
    w = WAVE[6:-6]
    y = flux[:, 6:-6]
    flat = y - gaussian_filter1d(y, 20, axis=1)
    grid = np.arange(-350.0, 351.0, 2.0)
    xp = WAVE[win]

    def delta(keep):
        vals = []
        for which in [red, blue]:
            chosen = which & keep
            a = weight(groups[chosen])
            vals.append(
                (
                    np.average(flat[chosen], axis=0, weights=a),
                    np.average(m[chosen], weights=a),
                )
            )
        (fr, mr), (fb, mb) = vals
        blue_spec = np.interp(xp, w, fb)
        shifted = np.array([np.interp(xp * (1 + v / C), w, fr) for v in grid])
        shifted -= shifted.mean(axis=1, keepdims=True)
        blue_spec -= blue_spec.mean()
        cc = (
            shifted
            @ blue_spec
            / np.linalg.norm(shifted, axis=1)
            / np.linalg.norm(blue_spec)
        )
        return mr - mb, grid[np.argmax(cc)], cc

    expected, measured, cc = delta(np.ones(len(m), bool))
    trials = np.array([delta(groups != g)[:2] for g in np.unique(groups)])
    print(
        "Non-Ca red/blue counts, expected and measured difference and leave-one range, correlation",
        red.sum(),
        blue.sum(),
        expected,
        measured,
        trials[:, 1].min(),
        trials[:, 1].max(),
        cc.max(),
    )
    pd.DataFrame({"shift_kms": grid, "correlation": cc}).to_csv(
        "alignment.csv", index=False, float_format="%.8g"
    )


def main():
    check_rvs()
    t, flux, ids, nccd = gaia()
    p = phase(t)
    m, w = tracks(p)
    groups = np.cumsum(np.r_[False, np.diff(t) > 1])
    print(
        "Groups",
        np.bincount(groups),
        "phase deciles",
        np.histogram(p, bins=np.linspace(0, 1, 11))[0],
    )
    check_velocity(flux, p, groups)
    raw, norm = sample(flux, p)
    y = raw[:, :, CENTRAL]
    b = infer(p, y, groups)
    rows = []
    for k, j in enumerate([0, 2, 5]):
        fake = inject(flux, p, norm, k)
        new, _ = sample(fake, p)
        diff = system(p, new[:, :, CENTRAL], groups)[0] - b
        print("Recovered", NAMES[j], diff.round(6))
        rows.append(dict(experiment="inject " + NAMES[j], **dict(zip(NAMES, diff))))
    for offset in [-400, 400]:
        shift = raw[:, :, np.abs(GRID - offset) <= 300]
        coef = system(p, shift, groups)[0]
        print("Displaced", offset, coef.round(6))
        rows.append(dict(experiment=f"control {offset:+d}", **dict(zip(NAMES, coef))))
    pd.DataFrame(rows).to_csv("checks.csv", index=False, float_format="%.9g")
    # Per-transit profile contrasts for illustration. Their means are not absolute EWs.
    wt = weight(groups)
    x = design(p)
    residual = y.transpose(0, 2, 1) - (x[:, :, 2:] @ b[2:])[:, :, None]
    differenced = proj(residual, wt)
    g = detrend(np.exp(-0.5 * (U[None, :, None] / WIDTH) ** 2))[0, :, 0]
    amp = np.einsum("ntk,t->nk", differenced, g) / (g @ g)
    out = pd.DataFrame(
        {
            "transit_id": ids,
            "bjd_tdb": t,
            "phase": p,
            "phase_error": phase_err(t),
            "group": groups + 1,
            "ccd_count": nccd,
            "m_kms": m,
            "opposite_kms": w,
            "m_contrast": amp.mean(axis=1),
        }
    )
    for c, line in zip(CA, amp.T):
        out["m_" + str(c)] = line
    out.to_csv("epochs.csv", index=False, float_format="%.12f")
    mean = np.average(y, axis=0, weights=wt)
    pd.DataFrame(dict(velocity=U, **{str(c): a for c, a in zip(CA, mean)})).to_csv(
        "profiles.csv", index=False, float_format="%.9g"
    )
    print(
        "Mean M profiles at nominal line centres",
        mean[:, 30],
        "phase error range",
        phase_err(t).min(),
        phase_err(t).max(),
    )


if __name__ == "__main__":
    main()
