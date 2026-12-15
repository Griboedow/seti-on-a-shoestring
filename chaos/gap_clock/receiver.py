"""A receiver sees an ordered list of angles. Only the indexed control gets blank markers."""
from typing import NamedTuple
import numpy as np


BLOCK = 1024
LENGTH = 3 * BLOCK
PERIODS = range(4, 13)


class Clock(NamedTuple):
    p: int
    compact: bool
    offset: int

    @property
    def stride(self):
        return self.p - int(self.compact)

    @property
    def end(self):
        return 2 if self.compact else 3

    def earlier(self):
        return Clock(self.p, self.compact, (self.offset-1) % self.stride)


def residual(y, end):
    return 2*y[:-end] - 3*y[1:len(y)-end+1] + y[end:]


def acquire(y, blank=None):
    if blank is not None:
        missing = np.flatnonzero(blank)
        p = int(missing[1] - missing[0])
        assert np.all(np.diff(missing) == p)
        candidate = Clock(p, False, (int(missing[0])-2) % p)
        return candidate, candidate
    best = [(-np.inf, None), (-np.inf, None)]
    for compact in (False, True):
        h = -np.cos(8*residual(y, 2 if compact else 3))
        finite = np.isfinite(h)
        t = np.flatnonzero(finite)
        for p in PERIODS:
            stride = p - int(compact)
            n = np.bincount(t % stride, minlength=stride)
            z = np.bincount(t % stride, weights=h[finite], minlength=stride)
            for k, divisor in enumerate((np.sqrt(n), n)):
                a = np.divide(z, divisor, out=np.full(stride, -np.inf), where=n>0)
                o = int(a.argmax())
                if a[o] > best[k][0]:
                    best[k] = (a[o], Clock(p, compact, o))
    return best[0][1], best[1][1]


def read(y, clock, start):
    t = np.arange((clock.offset-start) % clock.stride, len(y)-clock.end, clock.stride)
    r = residual(y, clock.end)[t]
    keep = np.isfinite(r)
    r = r[keep]
    if not len(r):
        return -np.inf, False, t[keep]+start, r
    z = -np.cos(8*r).sum()/np.sqrt(len(r))
    signs = np.sign(np.sin(r))
    ok = (z >= 2 and np.cos(2*r).mean() >= .4 and
          (signs > 0).mean() >= .20 and (signs < 0).mean() >= .20)
    return z, bool(ok), t[keep]+start, signs


def track(y, initial):
    # One additional deletion may have occurred. Use no labels or native indices.
    alternative = initial.earlier()
    if read(y, alternative, BLOCK)[0] > read(y, initial, BLOCK)[0]:
        return alternative
    return initial
