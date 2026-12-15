"""Two appearances on a circular orbit and an exact shared inclination search."""

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parent
GM = 1.3271244e20
RSUN = 695_700_000.0
LIMIT = 7.815
DATA_SHA256 = "e27af8c8509ed004b381959a718c865b7ef24ee37b83b80dae3a645d7a5f60c7"
DUR, EDUR, DEPTH, EDEPTH = range(4)


def read(include_suspect=False):
    path = ROOT / "events.csv"
    assert (
        hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        == DATA_SHA256
    )
    d = pd.read_csv(path)
    if not include_suspect:
        d = d[d.suspect == 0]
    x = d[["duration_h", "duration_error_h", "depth_ppm", "depth_error_ppm"]].to_numpy(
        dtype=float
    )
    return d.event.to_numpy(), d.bkjd.to_numpy(), d.time_error_d.to_numpy(), x


def save(x, name):
    pd.DataFrame(x).to_csv(
        ROOT / name, index=False, lineterminator="\n", float_format="%.12g"
    )


def axis(period_d, radius=1.14):
    """Semimajor axis in stellar radii."""
    return np.cbrt(GM * (period_d * 86400 / (2 * np.pi)) ** 2) / (radius * RSUN)


def transit(period, a, k, u):
    """Total duration in hours from first to last contact."""
    chord2 = (1 + k) ** 2 - (a * u) ** 2
    sn = np.sqrt(np.maximum(0, chord2) / (1 - u**2)) / a
    return (24 / np.pi) * period * np.arcsin(sn)


def invert(duration, period, a, k):
    """Projected inclination for a duration, clipped at the central transit."""
    sn2 = np.sin(np.pi * np.maximum(0, duration) / (24 * period)) ** 2
    return np.sqrt(np.maximum(0, ((1 + k) ** 2 / a**2 - sn2) / (1 - sn2)))


def weighted(x, s, y, t):
    var = 1 / (1 / s**2 + 1 / t**2)
    return var * (x / s**2 + y / t**2), var


@dataclass
class Intervals:
    low: np.ndarray
    high: np.ndarray
    shape_q: np.ndarray
    mean: np.ndarray
    dmean: np.ndarray
    width: np.ndarray
    k: np.ndarray
    minimum: np.ndarray
    maximum: np.ndarray


class Window:
    """Fixed times and all possible two-appearance edges, in chronological order."""

    def __init__(self, t, radius=1.14, allowance=0.05, point=False):
        self.t = np.asarray(t)
        assert np.all(np.diff(t) > 0)
        self.radius = radius
        self.allowance = allowance
        self.point = point
        self.mid = (t[0] + t[-1]) / 2
        self.split = int(np.searchsorted(t, self.mid))
        i, j = np.triu_indices(len(t), 1)
        p = t[j] - t[i]
        take = (t[i] - p < t[0]) & (t[j] + p > t[-1])
        self.i, self.j, self.p = i[take], j[take], p[take]
        self.a = axis(self.p, radius)
        assert (t[self.i] < self.mid).all() and (t[self.j] > self.mid).all()
        self.index = np.full((self.split, len(t) - self.split), -1, dtype=int)
        self.index[self.i, self.j - self.split] = np.arange(len(self.i))

    def intervals(self, shape):
        """One or more catalogs, each with rows (duration, error, depth, error)."""
        x = shape[..., self.i, :]
        y = shape[..., self.j, :]
        tx, sx, dx, ex = np.moveaxis(x, -1, 0)
        ty, sy, dy, ey = np.moveaxis(y, -1, 0)
        shape_q = (tx - ty) ** 2 / (sx**2 + sy**2) + (dx - dy) ** 2 / (ex**2 + ey**2)
        mean, var = weighted(tx, sx, ty, sy)
        dmean, _ = weighted(dx, ex, dy, ey)
        width = np.sqrt(var + (mean * self.allowance) ** 2)
        k = np.zeros_like(dmean) if self.point else np.sqrt(dmean / 1e6)
        upper = (1 - k) / self.a
        minimum = transit(self.p, self.a, k, upper)
        maximum = transit(self.p, self.a, k, 0.0)
        delta = np.sqrt(np.maximum(0, LIMIT - shape_q)) * width
        ok = (shape_q <= LIMIT) & (mean + delta >= minimum) & (mean - delta <= maximum)
        lo = invert(mean + delta, self.p, self.a, k)
        hi = np.minimum(upper, invert(mean - delta, self.p, self.a, k))
        return Intervals(
            np.where(ok, lo, np.inf),
            np.where(ok, hi, -np.inf),
            shape_q,
            mean,
            dmean,
            width,
            k,
            minimum,
            maximum,
        )

    def match(self, ids):
        """Exact maximum bipartite matching. Zero-weight fillers are discarded."""
        if len(ids) == 0:
            return np.empty(0, dtype=int)
        edges = np.zeros_like(self.index, dtype=np.int8)
        edges[self.i[ids], self.j[ids] - self.split] = 1
        r, c = linear_sum_assignment(edges, maximize=True)
        return self.index[r, c][edges[r, c] > 0]

    def best(self, lo, hi):
        """Only lower endpoints can add edges. Include coincident endpoints."""
        good = np.flatnonzero(lo <= hi)
        if len(good) < 2:
            return good
        start = np.sort(lo[good])
        count = np.searchsorted(start, start, side="right") - np.searchsorted(
            np.sort(hi[good]), start, side="left"
        )
        best = good[:1]
        # Visiting the densest sets first prunes any sets with too few edges.
        for j in np.argsort(-count, kind="stable"):
            if count[j] <= len(best):
                break
            u = start[j]
            ids = good[(lo[good] <= u) & (hi[good] >= u)]
            current = self.match(ids)
            if len(current) > len(best):
                best = current
        return best

    def scores(self, samples):
        g = self.intervals(samples)
        return np.fromiter(
            (len(self.best(l, h)) for l, h in zip(g.low, g.high)),
            dtype=int,
            count=len(samples),
        )

    def trial(self, shape):
        g = self.intervals(shape)
        chosen = self.best(g.low, g.high)
        values = {
            "timing_only": len(self.match(np.arange(len(self.p)))),
            "timing_and_shape": len(self.match(np.flatnonzero(g.shape_q <= LIMIT))),
            "independent_tilts": len(self.match(np.flatnonzero(g.low <= g.high))),
            "K": len(chosen),
        }
        return values, g, chosen

    def strata(self, pieces):
        """Equal-time partitions with the rightmost observation in the last bin."""
        cut = np.linspace(self.t[0], self.t[-1], pieces + 1)
        t = np.searchsorted(cut[1:-1], self.t, side="right")
        return [np.flatnonzero(t == j) for j in range(pieces)]


def valid(t, shapes):
    durations = shapes[..., DUR]
    return np.all(durations[..., 1:] + durations[..., :-1] <= np.diff(t) * 48, axis=-1)


def relabel(rng, size, groups, n):
    perm = np.empty((n, size), dtype=np.intp)
    for idx in groups:
        perm[:, idx] = rng.permuted(np.broadcast_to(idx, (n, len(idx))), axis=1)
    return perm


def null_scores(rng, window, shape, pieces, n):
    """Draw n accepted random catalogs. Refit all possible orbits in every draw."""
    groups = window.strata(pieces)
    result = np.empty(n, dtype=int)
    filled = 0
    while filled < n:
        m = min(512, int((n - filled) * 1.5) + 10)
        proposals = shape[relabel(rng, len(shape), groups, m)]
        batch = proposals[valid(window.t, proposals)][: n - filled]
        if len(batch):
            result[filled : filled + len(batch)] = window.scores(batch)
            filled += len(batch)
    return result


def rank(observed, random):
    return (1 + np.sum(random >= observed)) / (1 + len(random))
