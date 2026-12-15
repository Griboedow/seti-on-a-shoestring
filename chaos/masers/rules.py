"""Circular restrictions on successive field phase changes within blocks."""
import numpy as np
from voltage import BASE, FS

WIDTHS = (1,2,4,8,16)
GAINS = (-3,-2,2,3)
DRAWS = 199


def average(z, width):
    return z.reshape(*z.shape[:-1],-1,width).mean(axis=-1)


def changes(y):
    r = y[...,1:]*y[...,:-1].conj()
    # A zero has undefined phase. Exclude a data failure rather than assigning a direction.
    if not (np.isfinite(r).all() and (abs(r)>0).all()):
        raise ValueError("Non-finite or zero phasor")
    return r/abs(r)


def mean(z):
    return z.mean(axis=(-2,-1))


def correlations(y):
    x,v = y[...,:-1],y[...,1:]
    return np.abs(mean(v*x.conj()))/np.sqrt(mean(abs(x)**2)*mean(abs(v)**2))


def moment(u,g):
    # u is exp(i*d). The sign below implements exp(i*(d_next - g*d)).
    v = u[...,:-1]
    if g > 0:
        v = v.conj()
    return mean(u[...,1:]*v**abs(g))


def settings(z, fixed=None):
    """Emit the full discovery grid or just one unchanged prediction."""
    rows = []
    for w in WIDTHS if fixed is None else [fixed["width"]]:
        y = average(z,w)
        u = changes(y)
        first = abs(mean(u[:,0]))
        for p in (0,1) if fixed is None else [fixed["pol"]]:
            for g in GAINS if fixed is None else [fixed["g"]]:
                m = moment(u[p],g)
                theta = float(np.angle(m[0])) if fixed is None else fixed["theta"]
                target, left, right = np.real(m*np.exp(-1j*theta))
                harmonic = abs(mean(u[p,0]**abs(g)))
                margin = min(target-.15,target-max(left,right)-.10,.25-max(first[p],harmonic))
                rows.append(dict(width=w,pol=p,g=g,theta=theta,score=float(target),
                                 left=float(left),right=float(right),first=float(first[p]),
                                 harmonic=float(harmonic),margin=float(margin),
                                 triples=y.shape[-2]*(y.shape[-1]-2)))
    return rows


def best(rows):
    return max(rows,key=lambda r:r["margin"])


def coherence(stage,line,z):
    rows = []
    for w in WIDTHS:
        y = average(z,w)
        for pol,(a,b,c) in enumerate(correlations(y)):
            rows.append(dict(stage=stage,line=line,width=w,pol=pol,step_us=w*BASE*1.e6/FS,
                             centre=a,left=b,right=c,terms=y.shape[-2]*(y.shape[-1]-1)))
    return rows


def null_draws(z, f, seed):
    """Identical random phase at a bin for all bands and both linear polarizations."""
    rng = np.random.default_rng(seed)
    spec = np.fft.fft(z,axis=-1)
    results = []
    for _ in range(DRAWS):
        rotation = np.exp(2j*np.pi*rng.random(spec.shape[-2:]))
        simulated = np.fft.ifft(spec*rotation,axis=-1)
        y = average(simulated[f["pol"],0],f["width"])
        score = (moment(changes(y),f["g"])*np.exp(-1j*f["theta"])).real
        results.append(float(score))
    return np.array(results)
