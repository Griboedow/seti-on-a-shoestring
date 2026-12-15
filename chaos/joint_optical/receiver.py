"""Find a period, learn a magnitude predictor and search signs for a shared parity."""
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "optical_blind"))
from detector import BLOCK, GAIN, POWER, TOL, clock, evaluate, models, ranks


@dataclass
class Exposure:
    cad: np.ndarray
    t: np.ndarray
    values: np.ndarray
    crowd: float


def timing(v):
    start = clock(v)
    if start is None:
        return None
    good = np.diff(v.cad) == 1
    t = ((v.t[1:]+v.t[:-1])*.5)[good]
    d = np.diff(v.values, axis=1)[:, good]**2
    d = np.minimum(d, np.quantile(d, .98, axis=1, keepdims=True))
    d -= d.mean(axis=1, keepdims=True)
    span = v.t[-1]-v.t[0]
    f0 = v.cad[-1]/span/start["period"]
    step = .25/span
    freq = np.clip(f0+np.arange(-2, 3)*step, 1/12, 1/2.5)
    z = np.exp((-2j*np.pi)*freq[:, None]*t) @ d[0]
    p = abs(z)**2
    j = p.argmax()
    f = freq[j]
    if 0 < j < len(freq)-1 and np.allclose(np.diff(freq[j-1:j+2]), step):
        l, m, r = p[j-1:j+2]
        if l+r < 2*m:
            f += step*np.clip(.5*(l-r)/(l-2*m+r), -.5, .5)
    coeff = d @ np.exp((-2j*np.pi*f)*t)
    pdc, sap, sky = abs(coeff)**2/(d*d).sum(axis=1)
    return dict(period=float(1/f), phase=float(-np.angle(coeff[0])/(2*np.pi) % 1),
                power=float(min(pdc, sap)), sky_power=float(sky),
                clock=bool(min(pdc, sap) >= POWER and sky < min(pdc, sap)/2))


def extract(v, fit):
    period = fit["period"]
    n = int(np.floor((v.t[-1]+.5)/period-fit["phase"]))//BLOCK
    edges = period*(np.arange(n*BLOCK+1)+fit["phase"])
    lo = np.searchsorted(v.t, edges[:-1]+.5).reshape(n, BLOCK)
    hi = np.searchsorted(v.t, edges[1:]-.5, side="right").reshape(n, BLOCK)
    valid = np.flatnonzero((hi > lo).all(axis=1))
    first, last = lo[valid, 0], hi[valid, -1]-1
    valid = valid[(v.cad[last]-v.cad[first]) == (last-first)]
    lo, hi = lo[valid], hi[valid]
    flux = v.values-v.values.mean(axis=1, keepdims=True)
    area = np.column_stack((np.zeros(3), np.cumsum(flux, axis=1)))
    y = (area[:, hi]-area[:, lo])/(hi-lo)
    x = np.arange(BLOCK)-(BLOCK-1)/2
    y -= y.mean(axis=-1, keepdims=True)
    y -= ((y*x).sum(axis=-1, keepdims=True)/(x@x))*x
    return y, BLOCK*valid


def codes(y, positions, frozen=None):
    """Use one global word phase across gaps. Never bridge two retained chunks."""
    bits = y > 0
    prefix = np.pad(np.cumsum(bits, axis=-1), ((0, 0), (0, 0), (1, 0)))
    options = []
    for w in range(5, 13) if frozen is None else [frozen["width"]]:
        phase = ((positions[:, None]+np.arange(BLOCK-w+1)) % w).ravel()
        odd = ((prefix[:, :, w:]-prefix[:, :, :-w]) % 2).reshape(3, -1)
        n = np.bincount(phase, minlength=w)
        ones = np.array([np.bincount(phase, weights=b, minlength=w) for b in odd])
        for parity in (0, 1) if frozen is None else [frozen["parity"]]:
            fail = ones if parity == 0 else n-ones
            for j in np.flatnonzero(n >= 40):
                options.append((float(fail[0, j]/n[j]), w, parity, int(j), int(n[j]),
                                tuple(map(int, fail[:, j]))))
    if not options:
        return dict(code=False)
    err, w, bit, phase, n, (bad, raw, sky) = min(options)
    frac = bits.mean(axis=(1, 2))
    imbalance = float(np.max(abs(frac[:2]-.5)))
    return dict(width=w, parity=bit, offset=phase, words=n, bad=bad, raw_bad=raw, sky_bad=sky,
                imbalance=imbalance, loss=err,
                code=bool(max(bad, raw) <= .18*n and sky >= .30*n and imbalance <= .15))


def score(v, a=None, model=None):
    if v is None or not v.crowd >= .8:
        return dict(status="crowded"), None
    r = timing(v)
    if r is None:
        return dict(status="timing"), None
    y, pos = extract(v, r)
    r["chunks"] = len(pos)
    if len(pos) < 8:
        return dict(r, status="short"), None
    r.update(codes(y, pos, a))
    if "width" not in r:
        return dict(r, status="words"), None
    z = ranks(y, "magnitude")
    if a is None:
        split = len(pos)//2
        train = models(ranks(y[:, :split], "magnitude"))
        diag = evaluate(train, ranks(y[:, split:], "magnitude"))
        model = models(z)
    else:
        diag = evaluate(model, z)
        r["period_error"] = float(abs(r["period"]/a["period"]-1))
    r.update({k: float(v) for k, v in diag.items()})
    r.update(status="usable", law=bool(r["score"] >= GAIN))
    if a is None:
        r["votes"] = sum(int(r[k]) for k in ("clock", "law", "code"))
    else:
        r["clock_pair"] = bool(a["clock"] and r["clock"] and r["period_error"] <= TOL)
        for k in ("law", "code"):
            r[k+"_pair"] = bool(a[k] and r[k])
        r["joint"] = all(r[k+"_pair"] for k in ("clock", "law", "code"))
    return r, model
