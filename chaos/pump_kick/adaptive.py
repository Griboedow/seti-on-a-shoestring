"""Independent check of propagation in physical displacement and velocity."""
import numpy as np
from scipy.integrate import solve_ivp

from model import W, COMMANDS, wrap, angle, residual, HERE


def cycle(x, k):
    n = len(x)
    freq = W + COMMANDS[k]/4 if k < 3 else W
    for stage in (2, 3, 4, 1):
        if stage == 2 and k >= 3:
            # Apply an exact angle change for the ideal intervention only.
            q = (x[:, 0] - 1j*x[:, 1]/W)*np.exp(1j*COMMANDS[k])
            x = x.copy()
            x[:, 0], x[:, 1] = q.real, -W*q.imag

        def rhs(t, value):
            a, da, b, db = value.reshape(n, 4).T
            aa = -W**2*a
            bb = -(2*W)**2*b
            if stage == 1:
                pump = 25*np.sin(3*W*t)
                aa += pump*b - .02*da**3
                bb += pump*a - .02*db**3
            elif stage == 2:
                aa = -freq**2*a
                bb -= 1.6*db
            elif stage == 3:
                aa += 4.4*a*b
                bb += 2.2*a*a
            elif stage == 4:
                aa -= 1.6*da
            return np.stack((da, aa, db, bb), axis=1).ravel()
        sol = solve_ivp(rhs, (0, 4), x.ravel(), method="DOP853", rtol=2e-11, atol=1e-14)
        assert sol.success
        x = sol.y[:, -1].reshape(n, 4)
    return x


def audit(q):
    u = np.array([1., W, 1., 2*W])
    x = q["z0"][::2048].copy()
    assert len(x) == 8
    v = cycle(x*u, 0)
    z = np.stack([cycle(v, k) for k in range(5)])
    w = cycle(z.reshape(-1, 4), 0).reshape(z.shape)
    ref = dict(z0=x, z1=v/u, q2=angle(z/u), q3=angle(w/u))
    err = {}
    for key in ["q2", "q3", "residual", "q1"]:
        if key == "residual":
            d = residual(ref) - residual(q)[:, ::2048]
        elif key == "q1":
            d = angle(ref["z1"]) - angle(q["z1"][::2048])
        else:
            d = ref[key] - q[key][:, ::2048]
        err[key] = float(np.max(abs(wrap(d))))
    return err


if __name__ == "__main__":
    with np.load(HERE/"states.npz", allow_pickle=False) as data:
        errs = audit(data)
    print(errs)
    assert max(errs.values()) < .002
