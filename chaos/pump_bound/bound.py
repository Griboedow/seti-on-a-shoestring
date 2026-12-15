"""Bound external work from archived endpoints. No trajectory integration."""
import hashlib
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "pump_window" / "packets.npz"
W = 2*np.pi
DESIGNS = {"selected": (8, 2), "original": (1, 1)}


def verify_hashes(name):
    for path, want in json.loads((HERE / name).read_bytes()).items():
        data = (HERE / path).read_bytes()
        if not path.endswith(".npz"):
            data = data.replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != want:
            raise ValueError(f"Digest mismatch: {path}")


def decay(s, a):
    """Analytic stage II propagator for (y, dy/dt divided by 2ω)."""
    t, g, w = 4*s, .8*a/s, 2*W
    h = np.sqrt(w*w - g*g)
    c, b = np.cos(h*t), np.sin(h*t)/h
    return np.exp(-g*t)*np.array([[c + g*b, w*b], [-w*b, c - g*b]])


def components(z):
    x, u, y, v = z.T
    return x*x + u*u, 4*(y*y + v*v)


def analysis(z0, z1, ends, s, a):
    M = decay(s, a)
    m = np.linalg.norm(M, 2)**2
    assert 0 < m < 1
    x0, y0 = components(z0)
    e0 = x0 + y0
    _, y1 = components(z1)

    def loss(z):
        y = z[:, 2:]
        return 4*np.sum(y*y - (y @ M.T)**2, axis=1)

    known = loss(z0) + loss(z1)
    report = dict(starts=len(e0), mean_initial=float(e0.mean()),
                  mean_known_loss=float(known.mean()), max_energy_retained=float(m))
    for name, sign, z3 in zip(("zero", "plus", "minus"), (0, 1, -1), ends):
        e3 = sum(components(z3))
        signed = e3 - e0 + known
        L = np.maximum(0., signed)
        stress = np.maximum(0., .99**2*(e3 + (1-m)*y1) - 1.01**2*(x0 + m*y0))
        assert np.all(stress <= L + 1.e-12)
        row = dict(mean_storage_change=float((e3-e0).mean()),
                   mean_net_floor=float(signed.mean()), mean_positive_floor=float(L.mean()),
                   mean_stress_floor=float(stress.mean()))
        if sign:
            d = sign*.995*np.pi/32
            r = 1 + d/(4*s*W)
            coeff = r*r-1 if sign > 0 else r**-2-1
            U = coeff*e0
            high = 1.01**2*U
            before = z1[:, 0]
            after = np.cos(d)*before + np.sin(d)*z1[:, 1]/r
            on, off = (r*r-1)*before**2, (1-r*r)*after**2
            row.update(
                mean_command_net=float((on + off).mean()),
                mean_command_positive=float((np.maximum(on, 0.) + np.maximum(off, 0.)).mean()),
                mean_regular_ceiling=float(U.mean()),
                mean_regular_x_ceiling=float(coeff*x0.mean()),
                ratio=float(L.sum()/U.sum()), stress_ratio=float(stress.sum()/high.sum()),
                above_100=int(np.count_nonzero(L > 100*U)),
                stress_above_100=int(np.count_nonzero(stress > 100*high)))
            row["passes"] = (min(row["ratio"], row["stress_ratio"]) > 100
                             and min(row["above_100"], row["stress_above_100"]) >= .95*len(e0))
        report[name] = row
    return report


def calculate():
    verify_hashes("plan.json")
    result = {}
    with np.load(SOURCE, allow_pickle=False) as archive:
        for design, (s, a) in DESIGNS.items():
            states = [archive[f"{design}_z{k}"] for k in (0, 1, 3)]
            assert [z.shape for z in states] == [(8192, 4), (8192, 4), (3, 8192, 4)]
            assert all(np.isfinite(z).all() for z in states)
            result[design] = analysis(*states, s, a)
    return result


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, allow_nan=False))
