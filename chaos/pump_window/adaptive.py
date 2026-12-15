"""Independent check in dimensional displacement-velocity coordinates."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from physics import HERE, W, D, measure, wrap
from validate import selection, BASE


def cycle(z, pars, inputs):
    scale, factor, pump = pars
    length = 4*scale
    units = np.array([1., W, 1., 2*W])
    q = (z * units).ravel()
    for stage in [2, 3, 4, 1]:
        def rhs(t, state):
            a, da, b, db = state.reshape(-1, 4).T
            aa = -W**2*a
            bb = -4*W**2*b
            if stage == 1:
                strength = 25*pump*np.sin(3*W*t)
                aa += (b*strength - .02*da**3)/scale
                bb += (a*strength - .02*db**3)/scale
            elif stage == 2:
                aa = -(W + inputs*.995*D/length)**2*a
                bb -= (1.6*factor/scale)*db
            elif stage == 3:
                aa += 4.4/scale*a*b
                bb += 2.2/scale*a**2
            else:
                aa -= (1.6*factor/scale)*da
            return np.stack((da, aa, db, bb), axis=1).ravel()
        sol = solve_ivp(rhs, (0., length), q, method="DOP853", rtol=2e-10, atol=1e-13)
        assert sol.success
        q = sol.y[:, -1]
    return q.reshape(-1, 4)/units


def audit(data, key, pars):
    z0, z1, z3 = [data[key+"_"+s] for s in ["z0", "z1", "z3"]]
    orig, keep = measure(z0, z1, z3)
    ix = np.flatnonzero(keep.all(axis=0))
    ix = ix[np.linspace(0, len(ix)-1, 8).astype(int)]
    a = z0[ix]
    b = cycle(a, pars, 0)
    c = cycle(np.tile(b, (3, 1)), pars, np.repeat([0, 1, -1], 8))
    d = cycle(c, pars, 0).reshape(3, 8, 4)
    r, valid = measure(a, b, d)
    assert valid.all()
    err = np.max(abs(wrap(r-orig[:, ix])))
    assert err < .002, (key, err)
    return float(err)


if __name__ == "__main__":
    with np.load(HERE/"packets.npz", allow_pickle=False) as data:
        for name, cfg in [("original", BASE), ("selected", selection())]:
            print(name, audit(data, name, cfg), flush=True)
