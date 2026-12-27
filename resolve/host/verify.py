"""Offline audit of the two nominal K2 shape fits, rederived from cached FITS files."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.interpolate import BSpline, RegularGridInterpolator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
close = np.testing.assert_allclose


def cached(path, sha):
    if not path.is_file():
        raise FileNotFoundError(f"Run shape.py to cache {path.name}")
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    return path


def scene():
    sha, fname = (ROOT / "smear/inputs.sha256").read_text().splitlines()[0].split()
    with fits.open(cached(ROOT / "five/irregular/scratch" / fname, sha)) as hd:
        raw = hd[1].data
        keep = np.flatnonzero(raw["QUALITY"] == 0)
        assert len(keep) == 3790 and np.all(np.diff(raw["CADENCENO"]) == 1)
        dt = hd[1].header["TIMEDEL"]
        grid = np.arange(len(raw))
        times = raw["TIME"].astype(float)
        valid = np.isfinite(times)
        times[~valid] = grid[~valid]*dt + np.interp(
            grid[~valid], grid[valid], (times - grid*dt)[valid])
        mask = (hd[2].data & 1) != 0
        y, x = np.where(mask)
        col = x + hd[1].header["1CRV5P"]
        image = raw["FLUX"][keep][:, mask].astype(float)
        pos = np.c_[raw["POS_CORR1"][keep], raw["POS_CORR2"][keep]].astype(float)
        assert np.isfinite(image).all() and np.isfinite(pos).all()

    # Build the same nuisance subspace on the full time grid before splitting.
    knots = np.r_[np.repeat(times.min(), 4), np.arange(times.min()+1, times.max()),
                  np.repeat(times.max(), 4)]
    basis = BSpline(knots, np.eye(len(knots)-4), 3)(times[keep])
    a, b = pos.T / .1
    t = times[keep] - times.mean()
    X = np.c_[basis, a, b, a*a, a*b, b*b, a**3, a*a*b, a*b*b, b**3, a*t, b*t]
    # Compute each exposure overlap from its two absolute endpoints.
    events = pd.read_csv(ROOT / "smear/events.csv")
    assert events.event.tolist() == list(range(1, 29))
    boxes = []
    for r in events.itertuples():
        lo = np.maximum(times-dt/2, r.bkjd-r.duration_hours/48)
        hi = np.minimum(times+dt/2, r.bkjd+r.duration_hours/48)
        boxes.append(r.depth_ppm*1.e-6*np.maximum(0, hi-lo)/dt)
    boxes = np.column_stack(boxes)
    quiet = np.convolve(boxes.sum(axis=1), np.ones(5), "same")[keep] == 0
    assert quiet.sum() == 3519

    # Interpolate the PRF on the detector, then in native pixel coordinates.
    sha = (ROOT / "halo/prf.sha256").read_text().split()[0]
    with fits.open(cached(HERE / "scratch/prf.fits", sha)) as hd:
        nodes = [hd[k] for k in (1, 4, 5)]
        vertices = np.array([[h.header["CRVAL1P"], h.header["CRVAL2P"], 1] for h in nodes])
        coeff = np.array([550, 231, 1]) @ np.linalg.inv(vertices)
        prf = sum(v*h.data.astype(float) for v, h in zip(coeff, nodes))
    axis = (np.arange(550)-274.5)/50
    interp = RegularGridInterpolator((axis, axis), prf, bounds_error=False, fill_value=0)
    center = pd.read_csv(ROOT / "halo/blend.csv").query('prf == "linear"').iloc[0]
    pos -= np.median(pos, axis=0)
    cx = center.x_median + pos[:, 0] - 2.48/3.97
    cy = center.y_median + pos[:, 1] + 2.18/3.97
    profile = np.maximum(0, interp((y-cy[:, None], x-cx[:, None])))
    B = profile * (image.sum(axis=1)/profile.sum(axis=1))[:, None]
    f = 1/(1+10**(.4*(12.684-9.562)))
    A = (image - f*B)/(1-f)
    return keep, X, quiet, boxes, np.c_[pos, keep], col, image, A, B


def residual(X, y):
    # Use SVD to avoid cancellation on partially supported spline columns.
    u, s, _ = np.linalg.svd(X, full_matrices=False)
    basis = u[:, s > s[0]*1.e-11]
    return y - basis @ (basis.T @ y)


def check(moving, ix, X, quiet, boxes, coords, col, image, A, B):
    def normalized(data):
        if moving:
            wing = np.c_[data[:, ~np.isin(col, [550, 551])], data[:, col == 551].sum(axis=1)]
        else:
            wing = data[:, col != 550]
        return wing/wing.sum(axis=1, keepdims=True)

    def table(fixed, motion):
        return pd.read_csv(HERE / ((motion if moving else fixed) + ".csv"))

    record = table("scores", "motion").iloc[0]
    assert record["mode"] == ("sum551" if moving else "pixels")
    saved = table("replays", "moved_replays")
    per_event = table("events", "omissions")
    assert per_event.event.tolist() == list(range(1, 29))
    W = normalized(image)
    # Finite differences on renormalized pixels replace the analytic derivative.
    dW = (normalized(image-1.e-6*B)-normalized(image+1.e-6*B)) / 2.e-6
    half = ix >= len(boxes)//2
    fold = ix*(8 if moving else 2)//len(boxes)
    weights = np.zeros_like(W)
    measured = np.zeros(len(ix))
    shifts = np.r_[0, np.linspace(1, len(boxes)-1, 512).round().astype(int)]
    H = np.column_stack([np.roll(boxes.sum(axis=1), s)[ix] for s in shifts])
    H[~quiet, 1:] = 0
    R = np.zeros_like(H)
    E = np.zeros_like(boxes[ix])
    for k in np.unique(fold):
        use = fold == k
        train = quiet & ~use
        aug = np.ones((len(ix), 1))
        mu = np.zeros(W.shape[1])
        if moving:
            train &= (ix < ix[use].min()-49) | (ix > ix[use].max()+49)
            mu = W[train].mean(axis=0)
            z = (coords - coords[train].mean(axis=0))/coords[train].std(axis=0)
            aug = np.c_[aug, z]
        assert not np.any(train & ((H[:, 0] > 0) | use))
        data = np.hstack([(W[train]-mu)*a[:, None] for a in aug[train].T])
        d = np.hstack([(dW[train]*a[:, None]).mean(axis=0) for a in aug[train].T])
        err = residual(X[train], data)
        cov = err.T @ err / train.sum()
        v = np.diag(cov)
        w = np.linalg.solve(cov+np.diag(.01*np.maximum(v, .01*np.median(v))), d)
        weights[use] = aug[use] @ (w/(d @ w)).reshape(aug.shape[1], -1)
        measured[use] = ((W[use]-mu)*weights[use]).sum(axis=1)
        E[use] = residual(X[use], boxes[ix[use]])
        R[use, 0] = E[use].sum(axis=1)
        m = use & quiet
        R[m, 1:] = residual(X[m], H[m, 1:])

    energy = (R**2).sum(axis=0)
    ok = energy >= .6*energy[0]
    np.testing.assert_array_equal(shifts[ok], saved["shift"])
    H, R, energy = H[:, ok], R[:, ok], energy[ok]
    close(energy, saved.energy, rtol=1.e-8)
    actual = measured @ R / energy
    close(actual, saved.observed, atol=3.e-7)
    if moving:
        flux = image.sum(axis=1)
        direct = (-flux/np.median(flux[quiet])) @ R / energy
        close(direct, saved.direct, atol=3.e-7)
        s, control = actual[1:], direct[1:]
        high = control >= np.quantile(control, .9)
        close([record.direct, record["corr"], record.mean_top, record.mean_all],
              [direct[0], np.corrcoef(s, control)[0, 1], s[high].mean(), s.mean()], atol=3.e-7)

    # Subtract the synthetic light in the input pixels before renormalizing.
    i, j = np.nonzero(H)
    additions = []
    for profile, key in [(A, "added_A"), (B, "added_B")]:
        delta = np.empty(len(i))
        for start in range(0, len(i), 4096):
            block = slice(start, start+4096)
            a, b = i[block], j[block]
            changed = normalized(image[a]-.88*H[a, b, None]*profile[a])
            delta[block] = ((changed-W[a])*weights[a]).sum(axis=1)
        additions.append(np.bincount(j, weights=R[i, j]*delta)/energy)
        close(additions[-1], saved[key], atol=1.e-7)
    close([actual[0], additions[0][0], additions[1][0]],
          [record.actual, record.expect_A, record.expect_B], atol=3.e-7)
    for m, obs, expect in [(~half, record["first"], record.expect_first),
                           (half, record["last"], record.expect_last)]:
        pick = (j == 0) & m[i]
        den = R[m, 0] @ R[m, 0]
        close([measured[m] @ R[m, 0]/den, delta[pick] @ R[i[pick], 0]/den],
              [obs, expect], atol=3.e-7)

    null = actual[1:]
    a, b = [null + inc[1:] for inc in additions]
    threshold = np.quantile(null, .99)
    lo, hi = np.quantile(b, [.01, .99])
    close([threshold, lo, hi], [record.q99, record.q01_B, record.q99_B], atol=3.e-7)
    hits = (b > threshold).sum()
    assert len(null) == record.n and hits == record.hits_B
    close([(null > threshold).mean(), (a > threshold).mean(), hits/len(b),
           (1+sum(null >= actual[0]))/len(actual), (1+sum(b <= actual[0]))/len(actual)],
          [record.zero, record.false_A, record.power, record["rank"], record.rank_B])
    sensitive = hits/len(b) >= .8 and max((a > threshold).mean(), (null > threshold).mean()) <= .05
    assert record.mismatch == (sensitive and actual[0] < lo and
                               record["first"] < record.expect_first and record["last"] < record.expect_last)
    assert record.supports == (sensitive and actual[0] > threshold and lo <= actual[0] <= hi and
                               min(record["first"], record["last"]) > 0)
    np.testing.assert_array_equal((boxes[ix] > 0).sum(axis=0), per_event.points)
    close(measured @ E/energy[0], per_event.contribution, atol=3.e-7)
    close(sum(per_event.contribution), actual[0], atol=3.e-7)
    for e, event in enumerate(per_event.itertuples()):
        other = np.delete(E, e, axis=1).sum(axis=1)
        omit = np.linalg.lstsq(other[:, None], measured, rcond=None)[0][0]
        free = np.linalg.lstsq(np.c_[other, E[:, e]], measured, rcond=None)[0][0]
        close([omit, free], [event.omitted, event.free_depth], atol=3.e-7)
    print(f"{record['mode']} score {actual[0]:+.6f}, B {additions[1][0]:+.6f}, "
          f"B 1st percentile {lo:+.6f}, {hits}/{len(b)} recovered, 28 event fits verified")


if __name__ == "__main__":
    data = scene()
    for moving in [False, True]:
        check(moving, *data)
