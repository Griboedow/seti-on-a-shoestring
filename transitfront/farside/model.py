"""Linear eclipse templates. Eliminate a common baseline before every depth fit."""
from pathlib import Path
import io
import tarfile

import numpy as np
import pandas as pd
from scipy.optimize import nnls

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent/'scratch/shutter'
SPLIT = 2458000.
WIDTH = np.array([.006, .010, .016, .024, .036, .052])
PHASE = np.arange(40, 161)/200
LAGS = np.arange(1, 200)/200
FMT = '%.12g'


def stars():
    a = pd.read_csv(SCR/'ecl.dat', sep=r'\s+', names='id i v p epoch d1 d2'.split(),
                    na_values='-')
    b = pd.read_csv(SCR/'ident.dat', sep=r'\s+', header=None, usecols=[0, 1],
                    names=['id', 'kind'])
    cat = a.merge(b, validate='1:1')
    used = set(pd.read_csv(ROOT.parent/'shutter/selection.csv').id)
    used.update(cat.query("i < 19.5 and p < 3 and d1 >= .15 and d2 >= .10").id)
    used.update(cat.query("kind=='NC' and i < 20.5 and d2 >= .20").id)
    sample = cat[~cat.id.isin(used)].query(
        "kind=='NC' and .5 <= p <= 100 and i < 19.7 and v>0 and d1>=.15 and d2>=.05 and d1>=1.25*d2")
    assert len(sample) == 1234
    return {r.id: r for r in sample.itertuples()}


def load(tag, keep=None):
    """Filter by identifier, passband and split before parsing magnitudes."""
    chosen = stars()
    with tarfile.open(SCR/'phot.tar.gz', 'r|gz') as archive:
        for member in archive:
            bits = member.name.split('/')
            if not member.isfile() or len(bits) != 3:
                continue
            band, key = bits[1], Path(bits[2]).stem
            if key not in chosen or band != ('V' if tag == 'V' else 'I'):
                continue
            if keep is not None and key not in keep:
                continue
            r = chosen[key]
            raw = archive.extractfile(member).read()
            if tag != 'V':
                raw = b'\n'.join(x for x in raw.splitlines() if x.strip() and
                                 ((float(x.split()[0]) < SPLIT) == (tag == 'early')))
            if not raw.strip():
                continue
            t, mag, error = np.loadtxt(io.BytesIO(raw), ndmin=2).T
            use = (mag > 10) & (mag < 25) & (error > 0) & (error <= .12)
            if use.sum() < 15:
                continue
            f = 10.**(-.4*(mag[use]-(r.v if band == 'V' else r.i)))
            e = f*error[use]*(.4*np.log(10))
            yield key, Series(t[use], ((t[use]-r.epoch)/r.p) % 1, f, e)


def distance(x):
    return abs((x+.5) % 1-.5)


def project(x, basis):
    return x-basis @ (basis.T @ x)


def orthogonal(x):
    q, s, _ = np.linalg.svd(x, full_matrices=False)
    return q[:, s > s[0]*1e-10]


class Series:
    def __init__(self, t, p, f, e):
        ix = np.argsort(t)
        self.t, self.p, self.f = t[ix], p[ix], f[ix]
        self.w = 1/np.maximum(e[ix], max(.01, .5*np.median(e)))
        self.nights = np.unique(np.floor(self.t), return_index=True)[1]
        # Fixed origin only affects the season boundaries.
        _, k = np.unique(np.floor((self.t-2450000)/365.25), return_inverse=True)
        theta = 2*np.pi*self.p
        base = np.column_stack([np.eye(k.max()+1)[k], np.cos(theta), np.sin(theta),
                                np.cos(2*theta), np.sin(2*theta)])
        self.q = orthogonal(base*self.w[:, None])
        self.y = project((1-self.f)*self.w, self.q)
        self.df = len(t)-self.q.shape[1]

    def templates(self, centers, widths):
        center, width = np.broadcast_arrays(np.atleast_1d(centers), np.atleast_1d(widths))
        x = distance(self.p[:, None]-center)/width
        core = np.logical_or.reduceat(x <= 1.5, self.nights, axis=0).sum(axis=0)
        box = x <= 3.
        values = np.zeros_like(x)
        values[box] = np.exp(-.5*x[box]**2)
        return project(values*self.w[:, None], self.q), core

    def direct(self):
        if self.df < 20 or len(self.nights) < 16:
            return
        phase = np.repeat(PHASE, len(WIDTH))
        width = np.tile(WIDTH, len(PHASE))
        g, nc = self.templates(0., WIDTH)
        h, nd = self.templates(phase, width)
        aa = np.sum(g*g, axis=0)[:, None]
        bb = np.sum(h*h, axis=0)
        ab = g.T @ h
        ya = (self.y @ g)[:, None]
        yb = self.y @ h
        det = aa*bb-ab*ab
        ok = (nc[:, None] >= 4) & (nd >= 4)
        ok &= distance(phase) > 3*(WIDTH[:, None]+width)
        ok &= det > 1e-9*aa*bb
        denom = np.where(ok, det, 1.)
        pa = (ya*bb-yb*ab)/denom
        pb = (yb*aa-ya*ab)/denom
        ok &= (pa > 0) & (pb > 0)
        if not ok.any():
            return
        delta = np.where(ok, pa*ya+pb*yb, -np.inf)
        i, j = np.unravel_index(np.argmax(delta), delta.shape)
        v = (self.y @ self.y-delta[i, j])/(self.df-2)
        se = np.sqrt(np.array([bb[j], aa[i, 0]])*max(v, 1.)/det[i, j])
        return dict(phase=phase[j], w1=WIDTH[i], w2=width[j], primary=pa[i, j],
                    secondary=pb[i, j], z1=pa[i, j]/se[0], z2=pb[i, j]/se[1],
                    nights1=nc[i], nights2=nd[j])

    def design(self, phase, w1, w2, lag):
        return self.templates([0., phase, lag, phase+lag], [w1, w2, w1, w2])


class Trials:
    """All nonoverlapping well-sampled lags for one fixed pair of direct eclipses."""
    def __init__(self, data, phase, w1, w2):
        ok = (distance(LAGS) > 6*max(w1, w2))
        ok &= (distance(LAGS-phase) > 3*(w1+w2)) & (distance(LAGS+phase) > 3*(w1+w2))
        lags = LAGS[ok]
        a, counts = data.templates([0., phase], [w1, w2])
        b, c1 = data.templates(lags, w1)
        c, c2 = data.templates(lags+phase, w2)
        chosen = (c1 >= 4) & (c2 >= 4) & (min(counts) >= 4)
        self.y, self.df = data.y, data.df
        self.lag = lags[chosen]
        if len(self.lag) == 0:
            return
        self.x = np.empty((len(self.lag), len(data.t), 4))
        self.x[:, :, :2] = a
        self.x[:, :, 2] = b[:, chosen].T
        self.x[:, :, 3] = c[:, chosen].T
        self.gram = self.x.transpose(0, 2, 1) @ self.x
        keep = np.linalg.cond(self.gram) < 1e9
        self.lag, self.x = self.lag[keep], self.x[keep]
        self.inv = np.linalg.inv(self.gram[keep])

    def choose(self, addition=0.):
        if len(self.lag) == 0:
            return
        y = self.y+addition
        projection = self.x.transpose(0, 2, 1) @ y
        depth = (self.inv @ projection[:, :, None])[:, :, 0]
        v = np.maximum(1., (y @ y-np.sum(depth*projection, axis=1))/(self.df-4))
        se = np.sqrt(np.diagonal(self.inv, axis1=1, axis2=2)*v[:, None])
        a, b, e, f = depth.T
        ok = (a > b) & (b > .02) & (e > 0) & (f > 0)
        with np.errstate(divide='ignore', invalid='ignore'):
            k = np.sqrt(e*f/(a*b))
            area = np.sqrt(e*a/(f*b))
            bright = np.sqrt(f*a/(e*b))
        ok &= (area >= .5) & (area <= 2.) & (bright >= 1.15) & (k >= .02) & (k <= .75)
        if not ok.any():
            return
        score = np.minimum(e/se[:, 2], f/se[:, 3])
        j = np.argmax(np.where(ok, score, -np.inf))
        return dict(lag=self.lag[j], score=score[j], d1=a[j], d2=b[j], e1=e[j], e2=f[j],
                    se1=se[j, 2], se2=se[j, 3], k=k[j], area=area[j], brightness=bright[j])


def direct_depth(x, y):
    return nnls(x[:, :2], y)[0]
