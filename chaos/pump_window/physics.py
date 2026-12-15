"""Parameterized pump stages. GPU imports are confined to the solver."""
import sys
from pathlib import Path
import numpy as np
from scipy.special import ndtr

HERE = Path(__file__).resolve().parent
W = 2*np.pi
D = np.pi/32
SIGMA = D/2


def initial(n, seed):
    rng = np.random.default_rng(seed)
    phases = rng.uniform(-np.pi, np.pi, (n, 2))
    r = rng.uniform(.25, 1.25, (n, 2))
    return (r*np.exp(-1j*phases)).view(np.float64).reshape(n, 4)


def angle(z):
    return np.arctan2(-z[..., 1], z[..., 0])


def radius(z):
    return np.hypot(z[..., 0], z[..., 1])


def wrap(x):
    return (x + np.pi) % W - np.pi


def linear(w, g, length):
    damped = np.sqrt(w*w - g*g)
    a, b = np.cos(length*damped), np.sin(length*damped)/damped
    return np.exp(-length*g)*np.array([[a+g*b, w*b], [-w*b, a-g*b]])


def matrix(pars, sign):
    s, a, k = pars
    length = 4*s
    phase = sign*.995*D
    r = 1+phase/(length*W)
    assert abs(phase) + np.arcsin(abs(np.sin(phase))*max(abs(r-1), abs(1/r-1))) <= D
    c, t = np.cos(phase), np.sin(phase)
    m = np.array([[c, t/r], [-t*r, c]])
    return (m, linear(W, .8*a/s, length), linear(2*W, .8*a/s, length),
            np.array([25*k/s, .02/s, 2.2/s, 0.]))


class GPU:
    def __init__(self):
        scratch = HERE.parent/"word_bank"/"scratch"/"gpu"
        if scratch.is_dir():
            sys.path.insert(0, str(scratch))
        import pyopencl as cl
        dev = next(d for p in cl.get_platforms() for d in p.get_devices(cl.device_type.GPU)
                   if "cl_khr_fp64" in d.extensions)
        self.device = dev.name, dev.driver_version, cl.VERSION_TEXT
        self.ctx = cl.Context([dev])
        self.queue = cl.CommandQueue(self.ctx)
        self.cl = cl
        prog = cl.Program(self.ctx, (HERE/"dynamics.cl").read_text()).build(options=["-cl-std=CL1.2"])
        self.step = cl.Kernel(prog, "advance")
        self.tables = {}

    def buf(self, a, mode):
        return self.cl.Buffer(self.ctx, mode | self.cl.mem_flags.COPY_HOST_PTR,
                              hostbuf=np.ascontiguousarray(a, dtype=np.float64))

    def run(self, z, pars, sign=0, rate=128, cycles=1):
        a = np.ascontiguousarray(z, dtype=np.float64)
        assert a.shape == (len(a), 4)
        buf = self.buf(a, self.cl.mem_flags.READ_WRITE)
        n = 4*pars[0]*rate
        key = (n, rate)
        if key not in self.tables:
            table = np.sin((1.5*W/rate)*np.arange(2*n+1))
            self.tables[key] = self.buf(table, self.cl.mem_flags.READ_ONLY)
        m1, m2, m3, coeff = matrix(pars, sign)
        for _ in range(cycles):
            self.step(self.queue, (len(a),), None, buf, self.tables[key], m1.tobytes(),
                      m2.tobytes(), m3.tobytes(), np.int32(n), np.float64(1/rate), coeff.tobytes())
        out = np.empty_like(a)
        self.cl.enqueue_copy(self.queue, out, buf, is_blocking=True)
        return out

    def packet(self, z0, pars, rate=128):
        z1 = self.run(z0, pars, rate=rate)
        z3 = []
        for sign in (0, 1, -1):
            z2 = self.run(z1, pars, sign=sign, rate=rate)
            z3.append(self.run(z2, pars, rate=rate))
        return z1, np.stack(z3)


def probability(theta, sd):
    """Probability that wrapped theta plus Gaussian noise has a positive sine."""
    theta = wrap(theta)
    return sum(ndtr(((2*k+1)*np.pi-theta)/sd) - ndtr((2*k*np.pi-theta)/sd)
               for k in range(-4, 5))


def measure(z0, z1, z3, threshold=.1):
    phase = wrap(2*angle(z0)-3*angle(z1)+angle(z3))
    mask = ((radius(z0) >= threshold) & (radius(z1) >= threshold) &
            (radius(z3) >= threshold) & np.isfinite(phase))
    return phase, mask


def metrics(z0, z1, z3, threshold=.1):
    r, keep = measure(z0, z1, z3, threshold)
    signs = np.array([[1.], [-1.]])
    passed = keep[1:]
    total = probability(signs*r[1:], np.sqrt(14)*SIGMA)
    both = passed & keep[0]
    diff = wrap(r[1:] - r[0])*signs
    close = (abs(diff - 4*D) <= D)
    return dict(n=len(z0), available=int(passed.sum()), weak=int((radius(z0)<.01).sum()),
                nonfinite=int((~np.isfinite(r)).sum()), coverage=float(passed.mean()),
                gross=float(np.where(passed, total, 0).mean()),
                given=float(total[passed].mean()) if passed.any() else 0.,
                free=int(keep[0].sum()), pairs=int(both.sum()),
                rms=float(np.degrees(np.mean(r[0, keep[0]]**2)**.5)) if keep[0].any() else None,
                close=float(close[both].mean()) if both.any() else None)
