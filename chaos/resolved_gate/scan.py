"""Resolved contrasts and rolls that keep the six-sample frame alignment fixed."""
from functools import lru_cache

import numpy as np

CHUNK = 2160
N = CHUNK-36
STEP = np.arange(36)
SECTORS = (53, 54, 55)
DEPTHS = (.0025, .005, .01, .02, .04, .08, .16)
NULLS = ("frame", "repeat", "reset", "sine", "noise")


def split(y, first):
    a = (-int(first)) % 36
    n = (y.shape[-1]-a)//CHUNK
    return y[..., a:a+n*CHUNK].reshape(*y.shape[:-1], n, CHUNK)


def profiles(data):
    """Inputs channel x chunk x sample. Return raw Q, counts and signed word sums."""
    x = data[..., :-2]+data[..., 1:-1]+data[..., 2:]
    h = x[..., :-3]-x[..., 3:]
    size = np.isfinite(h).sum(-1, keepdims=True)
    rms = np.sqrt(np.nansum(h*h, axis=-1, keepdims=True)/np.maximum(size, 1))
    h = np.clip(h/np.where(rms > 0, rms, 1.), -4., 4.)
    signed = h[..., :N].copy()
    square = signed**2
    for j in range(1, 6):
        part = h[..., 6*j:6*j+N]
        signed += part*(-1)**j
        square += part**2
    q = ((signed**2-square)/30).reshape(*signed.shape[:-1], -1, 36)
    good = np.isfinite(q)
    assert np.array_equal(good, np.broadcast_to(good[:1], good.shape))
    count = good[0].sum(axis=-2)
    raw = np.nansum(q, axis=-2)/np.maximum(count, 1)
    return raw, count, signed


@lru_cache(maxsize=24)
def rotations(sector, n):
    rng = np.random.default_rng([59127, sector])
    return np.eye(6)[rng.integers(6, size=(999, n))].reshape(999, -1)/n


def test(raw, count, sector):
    keep = count.min(1) >= 8
    n = int(keep.sum())
    if not n:
        return None
    r = raw[:, keep]
    by_frame = r.reshape(len(r), n, 6, 6)
    q = (by_frame-by_frame.mean(2, keepdims=True)).reshape(r.shape)
    rotated = np.stack([np.roll(q, -6*i, axis=-1) for i in range(6)], axis=2)
    mat = rotated.transpose(1, 2, 0, 3).reshape(n*6, -1)
    null = (rotations(sector, n) @ mat).reshape(999, len(q), 36)
    z = q.mean(axis=1)
    peak = z.argmax(axis=1)
    # Allow for differences between the summation orders in BLAS and NumPy.
    fixed = (1+(null >= z-1e-12).sum(axis=0))/1000
    maximum = (1+(null.max(2) >= z.max(1)-1e-12).sum(axis=0))/1000
    return dict(raw=r.mean(1), z=z, peak=peak, fixed=fixed, maximum=maximum,
                chunks=n, complete=count[keep].sum(0))


def result(stats, i, anchor, acquire):
    if stats is None:
        return dict(peak=-1, chunks=0, rank=1., passed=False)
    peak = int(stats["peak"][i])
    rank = stats["maximum"][i] if acquire else stats["fixed"][i, anchor]
    raw = stats["raw"][i, anchor]
    z = stats["z"][i]
    return dict(peak=peak, chunks=stats["chunks"], words=stats["complete"][anchor],
                raw=raw, centered=z[anchor], margin=z[peak]-np.partition(z, -2)[-2],
                fixed=stats["fixed"][i, anchor], pmax=stats["maximum"][i],
                rank=rank, passed=bool(stats["chunks"] >= 10 and peak == anchor
                                       and rank <= .01 and raw > 0))


def schedule(mode, i, s, n):
    old = mode == "paired"
    rng = np.random.default_rng([9181, 600+i, s-53] if old else [68831, i, s])
    phase = (i % 6)*6 if old else i
    t = np.arange(n*CHUNK)
    p = rng.integers(36, size=n)[t//CHUNK] if mode == "reset" else phase
    w = (t-p)//36+1
    bits = rng.integers(2, size=n*60+1)
    if mode == "periodic":
        bits = np.arange(len(bits)) % 2
    frame = (t-p)//6
    half = (t-p)%6//3
    code = (bits[w]+frame) % 2
    if mode == "repeat":
        code = bits[w]
    elif mode == "frame":
        code = rng.integers(2, size=n*360+6)[frame+6]
    dimmed = (half != code).astype(float)
    if mode == "sine":
        dimmed = .5*(1-np.cos(2*np.pi*(t-phase+.5)/12))
    return phase, dimmed.reshape(n, CHUNK), bits


def replay(x, meta, mode, d, i, s):
    n = x.shape[1]
    phase, closed, bits = schedule(mode, i, s, n)
    if mode in ("flat", "noise"):
        sigma = np.array([meta.sap_error, meta.pdc_error])[:, None, None]
        draw = np.random.default_rng([58844, i, s]).normal(size=(n, CHUNK))
        x = np.where(np.isfinite(x), 1.+sigma*draw, np.nan)
    dilution = np.array([1. if mode == "paired" else meta.crowd, 1.])
    y = x*(1.-d*dilution[:, None, None]*closed[None])
    raw, count, signed = profiles(y)
    measured = test(raw, count, s)
    useful = (count.min(1) >= 8)
    vote = signed[:, useful, phase::36]
    labels = bits[1:].reshape(n, 60)[useful, :59]
    accuracy = np.nanmean(.5+.5*np.sign(vote)*(1-2*labels), axis=(1, 2))
    return phase, measured, accuracy

