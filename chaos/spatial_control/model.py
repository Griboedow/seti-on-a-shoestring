"""Independent scalar-field model and a deterministic pairwise-orthogonal schedule."""
from pathlib import Path
import hashlib
import io
import json
import sys
import zipfile

import numpy as np


HERE = Path(__file__).resolve().parent
N, T = 768, 10_000
ANGLES = (0, 20, 40)
RHO = np.array([.683, .8315 * np.exp(-1j * np.deg2rad(150))])
K = 2 * np.pi * 2.47e9 / 3e8


def lock():
    plan = json.loads((HERE / "plan.json").read_text())
    for name, digest in plan.items():
        b = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(b).hexdigest() != digest:
            raise ValueError(f"{name} differs from the frozen design")


def supplied():
    from scipy.io import loadmat

    sys.path.insert(0, str(HERE.parent / "spatial_phase"))
    from retrieve import fetch
    with zipfile.ZipFile(fetch("demo.zip")) as archive:
        name, = [s for s in archive.namelist() if s.endswith("/chaos_metasurface_pattern_1e4.mat")]
        code = loadmat(io.BytesIO(archive.read(name)), variable_names=["code"])["code"]
    assert code.shape == (N, T) and ((code == 0) | (code == 1)).all()
    return 1 - 2 * code.astype(np.int8)


def grid():
    cells = np.indices((32, 24)).reshape(2, -1).T
    return np.column_stack(((cells - [15.5, 11.5]) * .054, np.zeros(N)))


def paths(geo, angles=ANGLES):
    p = grid()
    source = np.array(([0, 0, 1.15], [.57, 0, .75])[geo])
    phi = np.deg2rad(angles)
    xyz = np.column_stack((np.full(len(phi), (.34, 0)[geo]), 3*np.sin(phi), 3*np.cos(phi)))
    d = np.linalg.norm(p - source, axis=1)
    r = np.linalg.norm(xyz[:, None, :] - p, axis=2)
    feed = np.sqrt(1 - ((p[:, 0] - source[0])/d)**2)
    return (1.8/68 * feed * source[2] * xyz[:, 2, None] / (d*r)**2
            * np.exp(-1j*K*(d+r)))


def geometry(geo):
    g = paths(geo)
    phase = np.angle(g[0].conj())
    code = ((phase < -np.pi/2) | (phase >= np.pi/2)).astype(int)
    focus = g @ RHO[code]
    loss = abs(focus[0]) - abs(focus[0] + g[0]*(RHO[1-code] - RHO[code]))
    value = loss / loss.max()
    count = (360, 174)[geo]
    order = np.argsort(-value, kind="stable")
    fixed = np.zeros(N, bool)
    fixed[order[:count]] = True
    high, low = value[order[count-1]], value[order[count]]
    a = g[:, fixed] @ RHO[code[fixed]] + RHO.mean() * g[:, ~fixed].sum(axis=1)
    b = g[:, ~fixed] * ((RHO[0] - RHO[1]) / 2)
    meta = dict(geometry="AB"[geo], fixed=count, free=N-count,
                demo_cutoff_count=int(sum(value > .5)), last_fixed=high, first_free=low,
                tied=int(high == low), weakest_axis=float(min(abs(a))))
    return dict(g=g, code=code, fixed=fixed, loss=loss, focus=focus, a=a, b=b, meta=meta)


def paley(q):
    i = np.arange(q)
    chi = np.full(q, -1, dtype=np.int16)
    chi[i*i % q] = 1
    chi[0] = 0
    h = np.ones((q+1, q+1), dtype=np.int16)
    h[1:, 1:] = chi[(i[None, :] - i[:, None]) % q] - np.eye(q, dtype=np.int16)
    np.testing.assert_array_equal(h @ h.T, (q+1)*np.eye(q+1, dtype=int))
    return h


def schedule():
    rows = 1 + 37*np.arange(N) % 9999
    assert len(set(rows)) == N and min(rows) > 0
    x, y = divmod(rows, 20)
    s = (paley(499)[x, :, None] * paley(19)[y, None, :]).reshape(N, T)
    assert (s.sum(axis=1) == 0).all()
    return s.astype(np.int8)


def field(m, signs):
    b = m["b"]
    assert signs.shape == (b.shape[1], T)
    z = np.vstack((b.real, b.imag)) @ signs.astype(float, order="C")
    return m["a"][:, None] + z[:3] + 1j*z[3:]


def metrics(h, axis):
    assert np.all(abs(axis) > 0)
    phase = np.angle(h * axis.conj()[:, None])
    sector = (abs(h) > 0) & (phase >= -np.pi/8) & (phase < np.pi/8)
    coherence = abs(h.mean(axis=1))**2 / (abs(h)**2).mean(axis=1)
    return np.stack((coherence, sector.mean(axis=1)), axis=1)


def prediction(m, q=None):
    """IID signs or random permutations given per-column sign means q."""
    a, b = m["a"], m["b"]
    if q is None:
        mu = a
        v = (abs(b)**2).sum(axis=1)
    else:
        n = b.shape[1]
        total = b.sum(axis=1)
        mu = a + np.mean(q) * total
        centered = (abs(b-b.mean(axis=1, keepdims=True))**2).sum(axis=1)
        v = np.mean(1-q*q)*n/(n-1)*centered + np.var(q)*abs(total)**2
    return abs(mu)**2 / (abs(mu)**2 + v)


def check_moments(m, h):
    a, b = m["a"], m["b"]
    d = h - a[:, None]
    for real, target in [(h.mean(axis=1), a), (d @ d.conj().T/T, b @ b.conj().T),
                         (d @ d.T/T, b @ b.T)]:
        np.testing.assert_allclose(real, target, atol=1e-11, rtol=0)
