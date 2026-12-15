"""Recheck GPU endpoints with CPU algebra and two different ODE integrations."""
import argparse
import hashlib
import json

import numpy as np
from scipy.linalg import expm

import model as m
from adaptive import audit
from readout import summary, success


def check(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            check(a[k], b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            check(x, y)
    else:
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=2e-10)


def algebra():
    for k in range(3):
        w = m.W + m.COMMANDS[k]/4
        expected = expm(4*np.array([[0, m.W], [-w*w/m.W, 0]]))
        np.testing.assert_allclose(m.stiffness(k), expected, atol=1e-12)
    for w in [m.W, 2*m.W]:
        expected = expm(4*np.array([[0, w], [-w, -1.6]]))
        np.testing.assert_allclose(m.decay(w), expected, atol=1e-12)
    # Independent Fourier evaluation of the sign probability.
    a = np.array([[-3.13, -.10, 0., 1.15], [.2, 1., -2, 3.14]])
    v = a*np.array([[1], [-1]])
    for s in [m.SIGMA, 2*m.SIGMA]:
        odd = np.arange(1, 120, 2)
        p = .5 + 2/np.pi*(np.sin(v[..., None]*odd)*np.exp(-7*(odd*s)**2)/odd).sum(axis=-1)
        np.testing.assert_allclose(p.mean(), success(a, s), atol=1e-13)


def main(full):
    for file in ("plan", "solver", "output_lock"):
        for name, digest in json.loads((m.HERE/(file+".json")).read_bytes()).items():
            b = (m.HERE/name).read_bytes()
            if not name.endswith(".npz"):
                b = b.replace(b"\r\n", b"\n")
            assert hashlib.sha256(b).hexdigest() == digest, name
    algebra()
    with np.load(m.HERE/"states.npz", allow_pickle=False) as data:
        q = dict(data)
    assert q["z0"].shape == (16384, 4) and q["q3"].shape == (5, 16384)
    assert all(np.isfinite(v).all() for v in q.values())
    info = summary(q)
    check(info, json.loads((m.HERE/"results.json").read_bytes()))
    a = info["detuned"]
    assert a["sign_shift"] == 1 and a["close"] < .95
    assert a["correct"][1] < info["physical_passive"][1] < .90
    assert info["refined_max_rad"] < .002
    # y2 is not used in the decision.
    np.testing.assert_array_equal(m.residual(q), m.residual({**q, "q2": None}))
    rows = slice(None, None, 512)
    observed = m.packet(q["z0"][rows], m.cpu_return)
    err = np.max(abs(m.wrap(m.residual(observed)-m.residual(q)[:, rows])))
    assert err < 1e-8
    print("Verified stage matrices, scores, refinement and CPU RK4. Maximum difference", err)
    if full:
        errors = audit(q)
        print("Adaptive DOP853 check", errors)
        assert max(errors.values()) < .002


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--full", action="store_true", help="Repeat the adaptive CPU check")
    main(p.parse_args().full)
