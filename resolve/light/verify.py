"""Read-only independent replay of wing photometry from the local K2 files.

Uses an SVD for nuisance subspaces, diagonal rescaling and a positive-definite
solve for ridge fits, explicit frame-by-frame injections, and empirical ranks.
Neither wing.py nor the earlier measurement modules are imported.
"""
from pathlib import Path
import hashlib
import os

for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = "1"

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.interpolate import BSpline, RegularGridInterpolator
from scipy.linalg import qr, solve, svd
from scipy.ndimage import label

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
CACHE = PROJECT / "five/irregular/scratch"
CAT = pd.read_csv(PROJECT / "halo_control/archive.csv").set_index("pl_name")
CAT.loc["K2-406 b", "pl_trandur"] = 4.8


def close(a, b, tol=2e-6):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def read(path, digest):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    return fits.open(path, memmap=False)


def profile(t, dt, star):
    def box(offset, hours, amp):
        # Intersection of two intervals from distance between their centers.
        length = hours / 24
        return amp * np.clip(((length + dt)/2 - abs(offset))/dt, 0, min(length/dt, 1))

    if star == "HD 139139":
        return np.array([box(t-r.bkjd, r.duration_hours, r.depth_ppm/1e6)
                         for r in pd.read_csv(PROJECT / "smear/events.csv").itertuples()])
    p = CAT.loc[star]
    depth = p.pl_trandep / 100 if np.isfinite(p.pl_trandep) else p.pl_ratror**2
    delta = t - (p.pl_tranmid - 2454833)
    return box(delta - np.rint(delta/p.pl_orbper)*p.pl_orbper, p.pl_trandur, depth)[None, :]


def nuisance(t, x, y):
    knots = np.r_[np.repeat(t.min(), 4), np.arange(t.min()+1, t.max()), np.repeat(t.max(), 4)]
    basis = BSpline(knots, np.eye(len(knots)-4), 3)(t)
    a, b = 10*x, 10*y
    age = t - t.mean()
    return np.c_[basis, a, b, a*a, a*b, b*b, a**3, a*a*b, a*b*b, b**3, a*age, b*age]


def remove(x, y):
    u, s, _ = svd(x, full_matrices=False)
    q = u[:, s > s[0]*1.e-11]
    # One control has a spline direction just on the published QR rank cutoff.
    # Match that rule if SVD would keep a different number of columns.
    z, r, _ = qr(x, mode="economic", pivoting=True)
    keep = abs(r.diagonal()) > abs(r.diagonal()).max()*1.e-11
    if keep.sum() != q.shape[1]:
        q = z[:, keep]
    return y-q@(q.T@y)


def new_fit(p, X, info, splits, ix, quiet):
    # Interleave the four regressors by pixel. The log total is unpenalized.
    total = p.sum(axis=1)
    frac = p / total[:, None]
    loss = np.zeros(len(ix))
    weights = np.zeros_like(frac)
    for k in np.unique(splits):
        test = splits == k
        train = quiet & ((ix < min(ix[test])-49) | (ix > max(ix[test])+49))
        z = (info-info[train].mean(axis=0))/info[train].std(axis=0)
        z = np.c_[np.ones(len(ix)), z]
        centered = frac - frac[train].mean(axis=0)
        terms = np.einsum("ni,nj->nij", centered[train], z[train]).reshape(train.sum(), -1)
        joint = remove(X[train], np.c_[terms, np.log(total[train])])
        y = joint[:, -1]
        a = joint[:, :-1]
        norms = np.sum(a*a, axis=0)
        scale = np.sqrt(np.maximum(norms, np.median(norms)/100))
        a = a/scale
        normal = a.T@a + .01*np.eye(len(scale))
        beta = solve(normal, a.T@y, assume_a="pos") / scale
        weights[test] = z[test]@beta.reshape(-1, 4).T
        loss[test] = np.einsum("ij,ij->i", centered[test], weights[test])-np.log(total[test])
    return loss, weights


def grid(h, ix, X, fold, quiet):
    shifts = np.r_[0, np.rint(np.linspace(1, len(h)-1, 512)).astype(int)]
    H = np.stack([np.roll(h, k)[ix] for k in shifts], axis=1)
    H[~quiet, 1:] = 0
    G = np.zeros_like(H)
    for k in np.unique(fold):
        use = fold == k
        G[use, 0] = remove(X[use], H[use, 0])
        use &= quiet
        G[use, 1:] = remove(X[use], H[use, 1:])
    E = np.sum(G*G, axis=0)
    keep = E >= .6*E[0]
    return shifts[keep], H[:, keep], G[:, keep], E[keep]


def measurements(star, campaign, filename, digest):
    is_target = star == "HD 139139"
    with read(CACHE/filename, digest) as hd:
        raw = hd[1].data
        hdr = hd[1].header
        dt = hdr["TIMEDEL"]
        t, x, y = [np.array(raw[k], dtype=float) for k in ("TIME", "POS_CORR1", "POS_CORR2")]
        index = np.arange(len(t))
        good = (raw["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(x) & np.isfinite(y)
        ok = np.isfinite(t)
        t = dt*index + np.interp(index, index[ok], (t-dt*index)[ok])
        boxes = profile(t, dt, star)
        h = boxes.sum(axis=0)
        if star.startswith("HD 106315"):
            other = "HD 106315 c" if star.endswith(" b") else "HD 106315 b"
            good &= profile(t, dt, other)[0] == 0
        clean = np.convolve((h > 0).astype(int), np.ones(5), "same") == 0
        plane = np.array(raw["FLUX"], dtype=float)
        active = hd[2].data % 2 == 1
        iy, ixp = np.where(active)
        if is_target:
            core = 550-hdr["1CRV5P"]
        else:
            core = np.argmax(np.median(np.nansum(plane[good & clean], axis=1), axis=0))
        left = (ixp != core) & (ixp != core+1)
        right = ixp == core+1

        def combine(p):
            return np.c_[p[:, left], p[:, right].sum(axis=1)]

        wing = combine(plane[:, active])
        good &= np.isfinite(wing).all(axis=1) & (wing.sum(axis=1) > 0)
        ids = np.where(good)[0]
        wing = wing[good]
        coords = np.c_[x[good], y[good], ids]
        X = nuisance(t[good], x[good], y[good])
        fold = np.floor(8*ids/len(index)).astype(int)
        quiet = clean[good]
        steps, H, G, E = grid(h, ids, X, fold, quiet)
        loss, w = new_fit(wing, X, coords, fold, ids, quiet)
        scores = G.T@loss/E
        halves = [fold < 4, fold >= 4]
        side = [loss[u]@G[u, 0]/np.sum(G[u, 0]**2) for u in halves]
        events = (np.any(boxes[:, good] > 0, axis=1).sum() if is_target else
                  len(set(label(h > 0)[0][good]) - {0}))
        energy = np.sum(h[good]**2)/np.sum(h**2)
        null = scores[1:]
        ordered = np.sort(null)
        frac, i = np.modf(.99*(len(null)-1))
        q = ordered[int(i)]*(1-frac)+ordered[int(i)+1]*frac
        depth = .88 if is_target else 1.
        gain = np.sum(-G*np.log(1-depth*H), axis=0)/E
        recovery = np.mean(null+gain[1:] > q)
        eligible = events >= 3 and energy >= .5 and recovery >= .8 and len(null) >= 100
        expected = pd.read_csv(HERE / ("scores.csv" if is_target else "controls.csv"))
        r = expected[(expected.star == star) & (expected.campaign == campaign)
                     & (expected["mode"] == "sum551") & (expected.ridge == .01)].iloc[0]
        print(star, campaign, events, len(null), "score", scores[0], "q99", q,
              "power", recovery, "eligible", eligible, flush=True)
        assert (r.events, r.n, r.trials, r.eligible) == (events, len(ids), len(null), eligible)
        close([scores[0], *side, q, recovery, energy, np.mean(null > q), np.mean(scores >= scores[0])],
              [r.scale, r.early, r.late, r.q99, r.power, r.retained, r.zero, r["rank"]])
        if is_target:
            shifts = pd.read_csv(HERE/"shifts.csv")
            np.testing.assert_array_equal(shifts["shift"], steps)
            close(shifts.energy, E, 1e-12)
            close(shifts.observed, scores)
            close(shifts.uniform, gain)
            assert scores[0] > q and sum(null >= scores[0]) == 5
            assert np.min(side) > 0
            full = plane[good][:, active]
            b = companion(coords, iy, ixp, combine)
            f = wing / full.sum(axis=1, keepdims=True)
            ratio = 10**(-.4*(12.684-9.562))
            for key, scene in [("A", f + ratio*(f-b)), ("B", b)]:
                delta = np.zeros_like(H)
                # Recompute normalized pixel fractions and log totals after
                # directly subtracting a loss from the chosen component.
                i, j = np.nonzero(H)
                for batch in np.array_split(np.arange(len(i)), 40):
                    k, m = i[batch], j[batch]
                    before = f[k]
                    after = before - .88*H[k, m, None]*scene[k]
                    def prediction(values):
                        s = values.sum(axis=1)
                        return np.sum(w[k]*(values/s[:, None]), axis=1)-np.log(s)
                    delta[k, m] = prediction(after)-prediction(before)
                contribution = (delta*G).sum(axis=0)/E
                close(contribution, shifts[key].values)
                checks = [np.sum(delta[u, 0]*G[u, 0])/np.sum(G[u, 0]**2) for u in halves]
                trials = null+contribution[1:]
                names = ["expected", "early", "late", "low", "high", "power"]
                close([contribution[0], *checks, *np.quantile(trials, [.01, .99]), np.mean(trials > q)],
                      [r[key+"_"+s] for s in names])
                print(key, "injection interval", np.quantile(trials, [.01, .99]),
                      "recovered", np.mean(trials > q), flush=True)
            # Fit a separate nuisance coefficient for the omitted event.
            cols = boxes[:, good].T.copy()
            for k in np.unique(fold):
                m = fold == k
                cols[m] = remove(X[m], cols[m])
            check = []
            for event in cols.T:
                included = cols.sum(axis=1)-event
                check.append(np.linalg.lstsq(np.c_[included, event], loss, rcond=None)[0][0])
            close(check, pd.read_csv(HERE/"omissions.csv").scale)
            m = active.copy()
            m[:, core] = False
            counts = raw["RAW_CNTS"][good][:, m].astype(float)
            counts *= hdr["GAIN"]/hdr["NUM_FRM"]/hdr["INT_TIME"]
            calibrated = plane[good][:, m]
            counts -= np.median((counts-calibrated)[quiet], axis=0)
            baseline = np.median(calibrated[quiet], axis=0)
            dark = baseline < np.quantile(baseline, .25)
            counts -= np.median((counts-calibrated)[:, dark], axis=1)[:, None]
            adj = np.zeros_like(full)
            adj[:, left | right] = counts
            rawloss, _ = new_fit(combine(adj), X, coords, fold, ids, quiet)
            rawscores = rawloss@G/E
            rawside = [rawloss[u]@G[u, 0]/np.sum(G[u, 0]**2) for u in halves]
            close([rawscores[0], *rawside, np.quantile(rawscores[1:], .99), np.mean(rawscores>=rawscores[0])],
                  pd.read_csv(HERE/"raw.csv").iloc[0].to_numpy())
            print("Raw-count scores and one-event omissions verified.", flush=True)
        return eligible


def companion(coords, iy, ixp, combine):
    pos = pd.read_csv(HERE.parent/"position/comparison.csv")
    star = pos[(pos.site == "median") & (pos.prf == "linear")].iloc[0]
    digest = (PROJECT/"halo/prf.sha256").read_text().split()[0]
    with read(HERE.parent/"host/scratch/prf.fits", digest) as prf:
        nodes = [prf[k] for k in (1, 4, 5)]
        points = np.array([[p.header["CRVAL1P"], p.header["CRVAL2P"]] for p in nodes])
        a, b = np.linalg.solve((points[:2]-points[2]).T, [550, 231]-points[2])
        stamp = sum(p.data.astype(float)*w for p, w in zip(nodes, [a, b, 1-a-b]))
    u = (np.arange(stamp.shape[0])-274.5)/50
    sample = RegularGridInterpolator((u, u), stamp, bounds_error=False, fill_value=0)
    x, y = (coords[:, :2]-np.median(coords[:, :2], axis=0)).T
    values = sample((iy-star.by-y[:, None], ixp-star.bx-x[:, None])).clip(0)
    return combine(values/values.sum(axis=1, keepdims=True))


if __name__ == "__main__":
    digest, filename = (PROJECT/"smear/inputs.sha256").read_text().splitlines()[0].split()
    measurements("HD 139139", "c15", filename, digest)
    files = pd.read_csv(PROJECT/"halo_control/inputs.csv").set_index("file")
    selected = []
    controls = pd.read_csv(PROJECT/"halo_control/results.csv")
    for record in controls.itertuples():
        epic = CAT.loc[record.name].epic_hostname.split()[-1]
        filename = f"ktwo{epic}-{record.campaign}_lpd-targ.fits.gz"
        digest = files.loc[filename, "sha256"]
        if measurements(record.name, record.campaign, filename, digest):
            selected.append((record.name, record.campaign))
    assert len(controls) == 12 and selected == [("Wolf 503 b", "c17")]
    print("All checks passed.")
