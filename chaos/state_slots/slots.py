"""Causal low-risk slots in calibrated, irregular light. No clock phase is fitted."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
PANELS = {"active":"return_visits", "hosts":"grammar_visits"}
NEIGHBORS = 48


def flux(row):
    if row["status"] != "ok" or row["crowd"] < .8:
        return None
    path = HERE.parent/PANELS[row["group"]]/"scratch"/f"lc_{row['TICID']}_{row['sector']}.npz"
    with np.load(path, allow_pickle=False) as z:
        assert str(z["sha256"]) == row["sha256"] and int(z["TICID"]) == row["TICID"]
        assert int(z["sector"]) == row["sector"]
        c, t, flags, p, a, b = [z[k] for k in ("cad", "time", "flag", "pdc", "sap", "background")]
    c = c-c[0]
    assert len(c) == row["n"] and (np.diff(c) > 0).all() and c[-1] < 100000
    ok = (flags == 0) & (p > 0) & (a > 0) & np.isfinite(np.stack([t,p,a,b])).all(axis=0)
    out = np.full((3, c[-1]+1), np.nan)
    out[:, c[ok]] = np.stack([np.log(p[ok]), np.log(a[ok]), b[ok]])
    return out


def partition(x, part):
    n = x.shape[1]
    if part == "train":
        return x[:, :n//2]
    if part == "cal":
        return x[:, n//2:3*n//4]
    if part == "discovery":
        return x[:, 3*n//4:]
    assert part == "all"
    return x


def cases(x):
    delta = np.diff(x, axis=1)
    w = np.lib.stride_tricks.sliding_window_view(delta[0], 9)
    i = np.flatnonzero(np.isfinite(w).all(axis=1))
    steps = np.pad(delta, ((0, 0), (1, 1)), constant_values=np.nan)
    t = i+9
    return dict(t=t, past=w[i, :8], y=steps[:, t], next=steps[:, t+1])


def robust(z):
    return np.maximum(1.4826*np.median(abs(z-np.median(z, axis=-1, keepdims=True)), axis=-1), 1.e-12)


def depth(err):
    if not len(err):
        return np.nan
    return float(-np.expm1(-2*np.quantile(abs(err), .8, method="inverted_cdf")))


def features(x):
    return np.column_stack((x[:, :4].sum(axis=1)/2, x[:, 4:]))


class Library:
    def __init__(self, base):
        self.scale = float(robust(base["y"][0]))
        self.x = features(base["past"])/self.scale
        self.y = base["y"][0]/self.scale
        self.tree = cKDTree(self.x)
        self.linear = []
        for m in (1, 4, 8):
            z = base["past"][:, -m:]
            c = np.linalg.lstsq(np.column_stack([np.ones(len(z)), z]), base["y"][0], rcond=None)[0]
            self.linear.append(c)

    def ordinary(self, x):
        return np.stack([np.zeros(len(x))]+[
            c[0]+x[:, 1-len(c):]@c[1:] for c in self.linear])

    def predict(self, past):
        rows = []
        for i in range(0, len(past), 1024):
            q = features(past[i:i+1024])/self.scale
            idx = self.tree.query(q, k=NEIGHBORS)[1]
            a, b = self.x[idx], self.y[idx]
            center, mu = a.mean(axis=1), b.mean(axis=1)
            a -= center[:, None]
            b -= mu[:, None]
            q -= center
            xt = a.transpose(0, 2, 1)
            cov = xt@a
            ridge = .003*np.trace(cov, axis1=1, axis2=2)/5+1.e-8
            cov += ridge[:, None, None]*np.eye(5)
            rhs = np.concatenate((xt@b[..., None], q[..., None]), axis=2)
            coef, influence = np.linalg.solve(cov, rhs).transpose(2, 0, 1)
            pred = mu+(q*coef).sum(axis=1)
            residual = b-(a@coef[..., None])[..., 0]
            leverage = 1/NEIGHBORS+(q*influence).sum(axis=1)
            risk = np.sqrt(np.mean(residual**2, axis=1)*(1+leverage))
            rows.append(np.column_stack([pred, risk])*self.scale)
        return np.concatenate(rows).T


def schedule(t, score, cut):
    due, keep = -1, []
    for i in np.flatnonzero(score <= cut):
        if t[i] >= due:
            keep.append(i)
            due = t[i]+10
    return np.array(keep, dtype=int)


def calibrate(lib, sample):
    y = sample["y"]
    linear = lib.ordinary(sample["past"])
    bias = np.median(y[0]-linear, axis=1)
    best = int(np.argmin([depth(y[0]-p-b) for p,b in zip(linear, bias)]))
    pred, risk = lib.predict(sample["past"])
    local_bias = float(np.median(y[0]-pred))
    threshold = float(np.quantile(risk, .2))
    quiet = float(np.quantile((sample["past"]**2).sum(axis=1), .2))
    ii = schedule(sample["t"], risk, threshold)
    err = y[:2, ii]-pred[ii]
    return dict(linear=best, linear_bias=float(bias[best]), local_bias=local_bias,
                threshold=threshold, quiet=quiet, cal_slots=len(ii),
                offsets=np.median(err, axis=1).tolist(), noise=robust(err).tolist(),
                sky=float(robust(y[2])))


def forecast(lib, params, sample):
    linear = lib.ordinary(sample["past"])[params["linear"]]+params["linear_bias"]
    pred, risk = lib.predict(sample["past"])
    slots = schedule(sample["t"], risk, params["threshold"])
    quiet = schedule(sample["t"], (sample["past"]**2).sum(axis=1), params["quiet"])
    return dict(linear=linear, local=pred+params["local_bias"], raw=pred, risk=risk,
                slots=slots, quiet=quiet)


def events(sample, forecast, params, shift=None):
    idx = forecast["slots"]
    y = sample["y"][:, idx].copy()
    tail = sample["next"][:, idx].copy()
    if shift is not None:
        y[:2] += shift
        tail[:2] -= shift
    valid = np.isfinite(tail).all(axis=0)
    abnormal = np.maximum(abs(y[2]), abs(tail[2])) > 5*params["sky"]
    err = y[:2]-forecast["raw"][idx]-np.asarray(params["offsets"])[:, None]
    scale = np.asarray(params["noise"])[:, None]
    down = valid & ~abnormal & ((err <= -3*scale) & (tail[:2] >= 1.5*scale)).all(axis=0)
    up = valid & ~abnormal & ((err >= 3*scale) & (tail[:2] <= -1.5*scale)).all(axis=0)
    n = int(valid.sum())
    lost = int((valid & abnormal).sum())
    a, b = int(down.sum()), int(up.sum())
    signal = n >= 64 and .20*n <= a <= .75*n and a-b >= .15*n and lost < .10*n
    return dict(complete=n, down=a, up=b, bad=lost, signal=bool(signal))


def evaluate(sample, f, params):
    y = sample["y"][0]
    local, linear = y-f["local"], y-f["linear"]
    s, q = f["slots"], f["quiet"]
    matched = np.rint(np.linspace(0,len(y)-1,len(s))).astype(int)
    cal = dict(n=len(y), slots=len(s), quiet=len(q), all_local=depth(local),
               all_linear=depth(linear), at_local=depth(local[s]), at_linear=depth(linear[s]),
               even_local=depth(local[matched]), even_linear=depth(linear[matched]),
               at_quiet=depth(linear[q]))
    cal.update(events(sample, f, params))
    return {**cal, **verdict(cal)}


def verdict(r):
    covered = min(r["slots"], r["quiet"]) >= max(64, .025*r["n"])
    scheduled = min(r[k] for k in ("all_local","all_linear","even_local","even_linear"))
    timed = covered and r["at_local"] <= .8*scheduled
    nonlinear = timed and r["at_local"] <= .8*min(r["at_linear"], r["at_quiet"])
    return dict(covered=bool(covered), timed=bool(timed), nonlinear=bool(nonlinear))
