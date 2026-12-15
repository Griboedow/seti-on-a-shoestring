"""A single bounded command between four unknown phase measurements."""
import numpy as np

ROWS = {
    "gain4": (4, 1, [4, -9, 6, -1]),
    "gain2": (2, 1, [2, -5, 4, -1]),
    "conjugate": (-1, 1, [1, -1, -1, 1]),
    "early": (1, 0, [-3, 4, 1, -2]),
    "middle": (1, 1, [1, -3, 3, -1]),
    "late": (1, 2, [2, -1, -4, 3]),
    "early_bound": (1, 0, [-2, 3, 0, -1]),
    "late_bound": (1, 2, [1, 0, -3, 2]),
}
D = np.pi/32
PASSIVE = tuple(k for k, (g, _, _) in ROWS.items() if g == 1)


def coefficients(k, when=None):
    """Signed readout response to each of three upstream innovations."""
    g, t, w = ROWS[k]
    a = np.array([sum(w[i] * g**(i-j) for i in range(j+1, 4)) for j in range(3)])
    return a, a[t if when is None else when]


def packets(x, off, cut, offset=0):
    """Return angles with axes [frame, band, time] and independent support flags."""
    n = x.shape[1]
    sigma = np.sqrt((abs(off)**2).mean(axis=1, keepdims=True)/2)
    eligible = (abs(x) >= 5*sigma).all(axis=0)
    starts = np.arange(offset, n-3, 4)
    indices = starts[:, None] + np.arange(4)
    keep = eligible[indices].all(axis=1)
    y, z = [np.angle(q[:, indices]).transpose(1, 0, 2) for q in (x, off)]
    for label, half in [("early", starts+3 < cut), ("late", starts >= cut)]:
        yield label, y[keep & half], z[keep & half], int(half.sum()), starts[keep & half]//4


def decisions(y, k, delta=D, noise=None, when=None):
    """Evaluate both signs on the same error. Output [draw, sign, frame, band]."""
    a, factor = coefficients(k, when)
    r = y @ ROWS[k][2]
    base = r[None, None]
    if noise is not None:
        base = base + (noise @ a)[:, None, :, None]
    sign = np.array([1., -1.])[None, :, None, None]
    return (np.sin(base + sign*factor*delta) >= 0) == (sign == 1)


def score(y, n, k, delta=D, noise=None, when=None):
    ok = decisions(y, k, delta, noise, when)
    joint = ok.all(axis=-1)
    full = n * ok.shape[0] * 2
    return dict(n=len(y), available=n, trials=joint.size, both=int(joint.sum()),
                positive=int(joint[:, 0].sum()), negative=int(joint[:, 1].sum()),
                first=int(ok[..., 0].sum()), second=int(ok[..., 1].sum()),
                retained=joint.mean().item() if joint.size else None,
                gross=float(joint.sum()/full) if full else None)


def evidence(r):
    """Final axes are [frame, band]. Leading axes index simulated placements."""
    if r.shape[-2] == 0:
        q = np.zeros(r.shape[:-2])
        return dict(shape=q, hemisphere=q, agreement=q, minority=q, passed=q.astype(bool))
    sign = np.sin(r) >= 0
    shape = (-np.cos(4*r)).mean(axis=-2).min(axis=-1)
    hemi = np.cos(r).mean(axis=-2).min(axis=-1)
    agree = (sign[..., 0] == sign[..., 1]).mean(axis=-1)
    minority = np.minimum(sign.mean(axis=-2), (~sign).mean(axis=-2)).min(axis=-1)
    good = ((shape >= .35) & (hemi >= .4) & (agree >= .8) &
            (minority >= .2) & (r.shape[-2] >= 24))
    return dict(shape=shape, hemisphere=hemi, agreement=agree, minority=minority, passed=good)


def interventions(y, rng, frames):
    n = len(y)
    s = 2*rng.integers(2, size=(64, n, 2))-1
    base = y @ ROWS["gain4"][2]
    ideal = np.deg2rad(rng.normal(size=(64, n, 2, 4))) @ ROWS["gain4"][2]
    alternator = 1 - 2*(frames % 2)
    return dict(measured=base+8*D*s[..., :1], independent=base+8*D*s,
                ideal=ideal+8*D*s[..., :1], alternating=base+8*D*alternator[:, None])
