"""Refit the original wing photometer and shift the two fixed halves in parallel."""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import sys
import hashlib
from pathlib import Path
HERE = Path(__file__).resolve().parent
NEAR = HERE.parent / "neighbors"
LIGHT = HERE.parent / "light"
sys.path.insert(0, str(LIGHT))
from wing import fit, study, residual, maximum_filter1d, np, fits, pd

TARGET = 249706694
META = pd.read_csv(NEAR / "stars.csv").set_index("epic")
HASHES = pd.read_csv(NEAR / "files.csv").set_index("epic")
CAT = pd.read_csv(NEAR / "geometry.csv").set_index("epic")
IDS = [TARGET, *sorted(set(CAT.index[CAT.kp.between(8.5, 10.5) & ~CAT.prior]) - {TARGET})]
assert len(IDS) == 23


def path(i):
    return NEAR / "scratch" / f"ktwo{i}-c15_lpd-targ.fits.gz"


def template():
    with fits.open(path(TARGET)) as hd:
        raw = hd[1].data
        t = raw["TIME"].astype(float)
        dt = hd[1].header["TIMEDEL"]
        ids = np.arange(len(raw))
        good = np.isfinite(t)
        t = np.interp(ids, ids[good], t[good]-dt*ids[good])+dt*ids
        assert len(t) == 4308
        return raw["CADENCENO"].astype(int), study.template(t, dt, None)


def measure(i, cad, h):
    assert hashlib.sha256(path(i).read_bytes()).hexdigest() == HASHES.sha256[i]
    core = META.column[i]
    with fits.open(path(i)) as hd:
        raw = hd[1].data
        assert np.array_equal(raw["CADENCENO"], cad)
        yy, xx = np.where((hd[2].data & 1) != 0)
        col = xx+hd[1].header["1CRV5P"]
        include = col != core
        light = raw["FLUX"][:, yy[include], xx[include]].astype(float)
        t, x, y = [raw[k].astype(float) for k in ("TIME", "POS_CORR1", "POS_CORR2")]
        keep = (raw["QUALITY"] == 0) & np.isfinite(t+x+y)
        keep &= np.isfinite(light).all(axis=1) & (light.sum(axis=1) > 0)

    right = col[include] == core+1
    assert right.any()
    wing = np.c_[light[keep][:, ~right], light[keep][:, right].sum(axis=1)]
    ix = np.flatnonzero(keep)
    quiet = maximum_filter1d(h, 5, mode="constant")[ix] == 0
    fold = ix*8//len(h)
    X = study.nuisance(t[ix], x[ix]/.1, y[ix]/.1)
    coords = np.c_[x[ix], y[ix], ix]
    loss, _ = fit(wing, X, coords, quiet, fold, ix, .01)
    if i == TARGET:
        ref = pd.read_csv(LIGHT / "cadences.csv")
        assert np.array_equal(ix, ref["index"]) and np.array_equal(quiet, ref.quiet)
        np.testing.assert_allclose(loss, ref.loss, atol=1.e-9, rtol=0)
    # A constant offset lies in the spline space. Remove it before projection.
    loss -= loss.mean()
    result = []
    n = len(h)//2
    shifts = np.arange(n)
    for side in [0, 1]:
        sel = (fold//4 == side)
        H = h[(ix[sel, None]-shifts) % n + n*side]
        H[~quiet[sel], 1:] = 0
        G = np.zeros_like(H)
        for k in range(side*4, side*4+4):
            m = fold[sel] == k
            G[m, 0] = residual(X[sel][m], H[m, 0])
            m &= quiet[sel]
            G[m, 1:] = residual(X[sel][m], H[m, 1:])
        E = (G*H).sum(axis=0)
        num = loss[sel] @ G
        rec = dict(epic=i, side=side, shift=shifts, n=sel.sum(), energy=E)
        def scale(v):
            return np.divide(v, E, out=np.zeros_like(E), where=E > 0)
        rec["score"] = scale(num)
        u, v = np.nonzero(H)
        d = .88*H[u, v]
        def gain(delta):
            return scale(np.bincount(v, weights=delta*G[u, v], minlength=n))
        for key, a in [("half", .5), ("full", 1.), ("reverse", -1.)]:
            rec[key] = gain(-np.log1p(-a*d))
        if i == TARGET:
            cols = ref.loc[sel].iloc[u]
            r, w, a, b = [cols[c].to_numpy() for c in ("wing_fraction", "wing_dot", "A_fraction", "A_dot")]
            rec["star_A"] = gain((w-d*b)/(r-d*a)-w/r-np.log1p(-d*a/r))
        result.append(pd.DataFrame(rec))
    print(i, "accepted", len(ix), "early/late", *[round(f.score.iloc[0], 5) for f in result], flush=True)
    return pd.concat(result)


if __name__ == "__main__":
    cad, h = template()
    output = pd.concat([measure(i, cad, h) for i in IDS])
    output.to_csv(HERE / "samples.csv.gz", index=False, float_format="%.11g",
                  compression={"method": "gzip", "mtime": 0})
