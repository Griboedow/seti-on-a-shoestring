"""Piecewise-linear interpolation of six measured frame differences."""
from functools import lru_cache

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

P = 144
NATIVE = 2160
GRID = 5
AXES = ("arrival", "camera")
SECTORS = (53, 54, 55)


def chunks(x, first):
    b = (-int(first)) % 36
    num = (x.shape[-1]-b)//NATIVE
    return x[..., b:b+num*NATIVE].reshape(*x.shape[:-1], num, NATIVE)


class Geometry:
    def __init__(self, x, offset):
        self.mask = np.isfinite(x[0])
        assert (np.isfinite(x) == self.mask).all()
        self.blocks = len(offset)
        complete = sliding_window_view(self.mask, 37, axis=-1).all(-1)
        self.block, self.start = np.nonzero(complete)
        t = 2000*np.arange(NATIVE)+offset.astype(np.int64)
        self.glide = float(np.max(np.ptp(sliding_window_view(offset, 37, axis=-1)[complete], axis=-1)))/100
        self.maps = []
        for axis in AXES:
            lo = t[self.block, self.start]
            hi = t[self.block, self.start+1]
            if axis == "camera":
                lo = 2000*self.start
                hi = lo+2000
            assert np.all((hi-lo >= 1995) & (hi-lo <= 2005))
            # Times are integer centiseconds. Include the left endpoint exactly once.
            points = (lo[:, None]+499)//500+np.arange(5)
            row, col = np.nonzero(500*points < hi[:, None])
            sample = points[row, col]
            g = (500*sample-lo[row])/(hi[row]-lo[row])
            assert np.all((g >= 0) & (g < 1))
            index = (P*self.block[row]+sample % P).astype(np.int32)
            counts = np.bincount(index, minlength=P*self.blocks).reshape(-1, P)
            self.maps.append((row.astype(np.int32), g, index, counts))
        self.keep = np.minimum(self.maps[0][3], self.maps[1][3]).min(1) >= 8

    def polynomial(self, y):
        # Linear interpolation of signed h makes the pair product quadratic.
        u = y[:, :-2]+y[:, 1:-1]+y[:, 2:]
        a = u[:, :-3]-u[:, 3:]
        scale = np.sqrt(np.nansum(a*a, axis=-1)/np.maximum(1, np.isfinite(a).sum(1)))
        h = np.clip(a/np.where(scale > 0, scale, 1.)[:, None], -4., 4.)
        base = self.block*h.shape[1]+self.start
        h = h.ravel()
        x = z = xx = xz = zz = 0.
        for j in range(6):
            v = h[base+6*j]
            d = h[base+6*j+1]-v
            x = x+(-1)**j*v
            z = z+(-1)**j*d
            xx = xx+v*v
            xz = xz+v*d
            zz = zz+d*d
        return (x*x-xx)/30, (x*z-xz)/15, (z*z-zz)/30

    def responses(self, y):
        assert np.all(np.isfinite(y) == self.mask)
        channels = []
        for series in y:
            a, b, c = self.polynomial(series)
            batch = []
            for row, g, idx, count in self.maps:
                value = a[row]+g*(b[row]+g*c[row])
                total = np.bincount(idx, weights=value, minlength=self.blocks*P)
                batch.append((total.reshape(-1, P)/np.maximum(count, 1))[self.keep])
            channels.append(batch)
        return np.array(channels).transpose(1, 0, 2, 3)


def center(x):
    z = x.reshape(*x.shape[:-1], 6, P//6)
    return (z-z.mean(axis=-2, keepdims=True)).reshape(x.shape)


@lru_cache(maxsize=32)
def rolls(s, n):
    draws = np.random.default_rng([82331, s]).integers(6, size=(999, n))
    return np.eye(6)[draws].reshape(999, -1)/n


def evaluate(raw, s, anchor=None):
    """Acquire each axis separately on sector 53 SAP. Carry both phases forward."""
    na, nc, n, p = raw.shape
    assert n >= 10 and p == P
    v = center(raw)
    avg = v.mean(2)
    peak = avg.argmax(-1)
    acquire = anchor is None
    if acquire:
        anchor = peak[:, 0]
    axis = np.arange(na)
    chunk = v[axis, :, :, anchor]
    observed = chunk.mean(2)
    agreement = raw.mean(2)[axis, :, anchor]
    if acquire:
        rotate = np.stack([np.roll(v, -24*j, axis=-1) for j in range(6)], axis=3)
        mat = rotate.transpose(2, 3, 0, 1, 4).reshape(6*n, -1)
        null = (rolls(s, n) @ mat).reshape(999, na, nc, p).max(3)
    else:
        take = (anchor[:, None]+np.arange(6)*24) % P
        options = v[axis[:, None], :, :, take]
        mat = options.transpose(3, 1, 0, 2).reshape(n*6, -1)
        null = (rolls(s, n) @ mat).reshape(999, na, nc)
    rank = (1+(null >= observed-1e-12).sum(axis=0))/1000
    passed = (rank <= .01) & (observed > 0.) & (agreement > 0.)
    return dict(anchor=anchor, peak=peak, observed=observed, agreement=agreement, rank=rank,
                passed=passed, chunk=chunk, curve=avg)


@lru_cache(maxsize=16)
def flips(n):
    return 2.*np.random.default_rng(55032).integers(2, size=(999, n))-1.


def preference(results):
    delta = [v["chunk"][0]-v["chunk"][1] for v in results[1:]]
    means = np.stack([x.mean(axis=1) for x in delta])
    weighted = np.concatenate([d/(2*d.shape[1]) for d in delta], axis=1)
    sim = flips(weighted.shape[1])@weighted.T
    rank = (1+(sim >= means.mean(0)-1e-12).sum(0))/1000
    detect = np.stack([r["passed"] for r in results]).all(axis=(0, 2))
    preferred = (means > 0).all() and (rank <= .01).all()
    return dict(arrival=bool(detect[0]), camera=bool(detect[1]), preference=bool(preferred),
                distinct=bool(detect[0] and preferred), sap_rank=rank[0], pdc_rank=rank[1],
                sap54=means[0, 0], sap55=means[1, 0], pdc54=means[0, 1], pdc55=means[1, 1])

