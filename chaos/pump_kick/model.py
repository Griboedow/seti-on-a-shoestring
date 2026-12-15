"""States are in the order (x, xdot/omega, y, ydot/(2 omega))."""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
W = 2*np.pi
DELTA = np.pi/32
SIGMA = DELTA/2
COMMANDS = np.array([0., .995*DELTA, -.995*DELTA, DELTA, -DELTA])
N = 16384
BURN = 32


def initial():
    rng = np.random.default_rng(31025)
    phases = rng.uniform(-np.pi, np.pi, (N, 2))
    r = rng.uniform(.25, 1.25, (N, 2))
    a = r*np.exp(-1j*phases)
    return a.view(np.float64).reshape(N, 4)


def angle(z):
    return np.arctan2(-z[..., 1], z[..., 0])


def wrap(x):
    return (x + np.pi) % W - np.pi


def stiffness(k):
    d = COMMANDS[k]
    ratio = 1 + d/(4*W) if k <= 2 else 1.
    c, s = np.cos(d), np.sin(d)
    return np.array([[c, s/ratio], [-s*ratio, c]])


def decay(w):
    g = .8
    wd = np.sqrt(w*w - g*g)
    a, b = np.cos(4*wd), np.sin(4*wd)/wd
    return np.exp(-4*g)*np.array([[a+g*b, w*b], [-w*b, a-g*b]])


def cpu_return(z, command=0, rate=128):
    """Vector RK4 with the same exact linear stages. Used for compact replay."""
    a = np.empty_like(z)
    a[:, :2] = z[:, :2] @ stiffness(command).T
    a[:, 2:] = z[:, 2:] @ decay(2*W).T
    h = 1./rate
    p = np.sin((3*W*.5*h)*np.arange(8*rate+1))

    def rhs(q, pump):
        x, u, y, v = q.T
        if pump is None:
            b = -W*x + (4.4/W)*x*y
            d = -2*W*y + (1.1/W)*x*x
        else:
            b = -W*x + (25/W)*pump*y - .02*W*W*u*u*u
            d = -2*W*y + (12.5/W)*pump*x - .08*W*W*v*v*v
        return np.stack((W*u, b, 2*W*v, d), axis=1)

    for on in (False, True):
        if on:
            a[:, :2] = a[:, :2] @ decay(W).T
        for i in range(4*rate):
            mid = p[2*i+1] if on else None
            b = rhs(a, p[2*i] if on else None)
            c = rhs(a+.5*h*b, mid)
            d = rhs(a+.5*h*c, mid)
            e = rhs(a+h*d, p[2*i+2] if on else None)
            a += h/6*(b+2*c+2*d+e)
    return a


def packet(z0, step):
    z1 = step(z0, 0)
    z2 = np.stack([step(z1, i) for i in range(len(COMMANDS))])
    z3 = step(z2.reshape(-1, 4), 0).reshape(z2.shape)
    return dict(z0=z0, z1=z1, q2=angle(z2), q3=angle(z3))


def residual(q):
    return wrap(2*angle(q["z0"])-3*angle(q["z1"])+q["q3"])
