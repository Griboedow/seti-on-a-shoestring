"""Metadata-only circular-orbit bank for HD 219134 b.

For each row of parameters(), columns are projected relative orbital speed
(m/s), first transit shift (s) and last transit shift (s). Absolute multipliers
use the same frequency convention as velocities.model.frequency_ratio.
"""
from functools import lru_cache
from pathlib import Path
import csv
import operator
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT.parent) not in sys.path:
    sys.path.insert(0,str(ROOT.parent))
from velocities.core import ANCHORS, DAY, GM, MASS, MASS_SD
from velocities.model import nominal, frequency_ratio

F0 = 1420495000.
F1 = 1665500000.
STEP = 20.
DT = 18.253611008
NT = 16
DF = 2.7939677238464355
A,B,N,S0,S1,INC,SI = ANCHORS["b"]
P0 = nominal()


def _read_header():
    with (ROOT.parent/"eight/headers.csv").open(newline="",encoding="utf-8-sig") as f:
        rows = sorted(csv.DictReader(f),key=lambda r:r["key"])
    keys = tuple(r["key"] for r in rows)
    assert keys == tuple(f"s{i:02d}_{j}" for i in range(8) for j in range(6))
    for r in rows:
        assert int(r["nt"])==NT and float(r["tsamp"])==DT
        assert np.isclose(-1e6*float(r["foff"]),DF)
    start = np.array([float(r["tstart"]) for r in rows])
    assert np.all(np.diff(start)>0)
    times = start[:,None]+np.arange(3)[None,:]*(NT*DT/2)/DAY
    times.setflags(write=False)
    return keys,times


KEYS,TIMES = _read_header()
ON = np.arange(0,48,2)


def projected_speed(p):
    """Match the two finite planet-mass corrections in velocities.model."""
    n = 2*np.pi/(p["b_P"]*DAY)
    k = (GM*p["mass"]*n)**(1/3)*np.sin(p["b_i"])
    v = k
    for _ in range(2):
        v = k/(1-p["b_K"]/v)**(1/3)
    return v


CENTRE = np.array([projected_speed(P0),0.,0.])
SIGMA = np.array([CENTRE[0]*np.hypot(MASS_SD/(3*MASS),np.deg2rad(SI)/np.tan(np.deg2rad(INC))),
                  np.hypot(120,S0*DAY),np.hypot(120,S1*DAY)])


def _draws(pars):
    pars = np.asarray(pars,dtype=float)
    if pars.ndim!=2 or pars.shape[1]!=3 or not np.isfinite(pars).all():
        raise ValueError("pars must be a finite array with shape (B, 3)")
    k,t1,t2 = pars.T
    p = {a:np.full(len(k),v) for a,v in P0.items()}
    p["b_Tc"] = A+t1/DAY
    p["b_P"] = (B+t2/DAY-p["b_Tc"])/N
    p["mass"] = (k/np.sin(p["b_i"]))**3*(1-p["b_K"]/k)/(GM*2*np.pi/(p["b_P"]*DAY))
    if (p["mass"]<=0).any() or (p["b_P"]<=0).any():
        raise ValueError("non-physical orbital parameters")
    return p


def predict(pars, times):
    """Return received/reference frequency, shape (B,) + shape(times).

    times is arbitrary MJD UTC at GBT. OFF times also follow HD 219134.
    All spectroscopic parameters retain their nominal values. A single
    effective mass encodes the supplied circular projected relative speed.
    """
    return frequency_ratio(times,body="b",draws=_draws(pars))


def metric(exponent=3.):
    """Principal axes after projecting out the common frequency intercept."""
    h = .01
    step = h*np.diag(SIGMA)
    Q = predict(np.vstack([CENTRE,CENTRE+step,CENTRE-step]),TIMES)[:,ON,:]
    q = Q[0,:,1]
    w = np.abs(Q[0,:,2]-Q[0,:,0])/NT
    j = (Q[1:4,:,1]-Q[4:,:,1]).T/(2*h)
    weights = w**(-exponent)
    offset = np.sum((weights*q)[:,None]*j,axis=0)/np.sum(weights*q*q)
    jac = j-q[:,None]*offset
    a = w**(2-exponent)
    x = jac*np.sqrt(a/a.sum())[:,None]/w[:,None]
    _,scale,rotation = np.linalg.svd(x,full_matrices=False)
    sign = np.sign(rotation[np.arange(3),np.abs(rotation).argmax(axis=1)])
    return scale, rotation*sign[:,None]


def iter_batches(batch_size=256, start=0, stop=None):
    """Yield (integer indices, B x 3 parameters, B x 48 x 3 multipliers).

    Global indices are zero-based, with the nominal orbit first. The last
    axis gives exposure start, midpoint and end. Stop is exclusive.
    """
    n = operator.index(batch_size)
    if n<=0:
        raise ValueError("batch_size must be positive")
    bank = parameters()
    lo,hi,_ = slice(start,stop).indices(len(bank))
    for i in range(lo,hi,n):
        j = min(i+n,hi)
        x = bank[i:j]
        yield np.arange(i,j),x,predict(x,TIMES)

# These rounded singular values and row vectors keep indexing stable across
# machines and Earth-orientation table updates. verify.py regenerates them.
SCALE = np.array([12.310152286,3.437620831,.350182580])
ROTATION = np.array([[.996942785,-.068068184,-.038364119],
                     [.078089197,.884803472,.459374459],
                     [.002675920,-.460965876,.887413827]])
PITCH = .31
RADIUS = 3.35
BETA = .32


def lattice(scale=SCALE,pitch=PITCH,radius=RADIUS,beta=BETA):
    """Body-centred cubic grid in a coordinate-wise compressed chart."""
    from scipy.special import ndtr, ndtri
    scale = np.asarray(scale)
    if beta>0:
        tt = scale*np.sqrt(2*np.pi/beta)
        lim = tt*(ndtr(radius*np.sqrt(beta))-.5)
    else:
        lim = scale*radius
    spans = np.ceil(lim/pitch).astype(int)
    points = []
    for shift in (0.,.5):
        u = [(np.arange(-n,n+1)+shift)*pitch for n in spans]
        u = [x[np.abs(x)<=v] for x,v in zip(u,lim)]
        if beta>0:
            x = [np.sign(a)*ndtri(np.abs(a)/b+.5)/np.sqrt(beta) for a,b in zip(u,tt)]
        else:
            x = [a/b for a,b in zip(u,scale)]
        p = np.stack(np.meshgrid(*x,indexing="ij"),axis=-1).reshape(-1,3)
        points.append(p[(p*p).sum(axis=1)<=radius**2])
    return np.vstack(points)


@lru_cache(maxsize=1)
def parameters():
    """Global read-only array. Row 0 is nominal, followed by increasing radius."""
    points = lattice()
    order = np.argsort(np.round((points*points).sum(axis=1),9),kind="stable")
    params = np.round(CENTRE+(points[order]@ROTATION)*SIGMA,7)
    params[0] = CENTRE
    assert len(params)==59411
    params.setflags(write=False)
    return params
