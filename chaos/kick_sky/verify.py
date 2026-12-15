"""Independent phase evolution, sample selection and counts for the Nançay test."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

from evaluate import HERE, nancay, run, tables
from packet import ROWS, PASSIVE, packets, decisions, D, coefficients


def evolve(y, k, delta, draws, rng, when=None):
    """Evolve without using analytical response factors or linearizing any angle."""
    g, t, w = ROWS[k]
    if when is not None:
        t = when
    a, b, c, initial = rng.uniform(-np.pi, np.pi, (4, len(y), 1))
    result = []
    for sign in (1, -1):
        x = initial
        r = 1
        for j in range(4):
            q = np.exp(1j*(a+j*b+x+y[..., j]))
            r = r*q**w[j]
            if j < 3:
                x = (g*(x + sign*delta*(j == t) + draws[..., j, None]) + c) % (2*np.pi)
        result.append((r.imag >= 0) == (sign == 1))
    return np.stack(result, axis=1)


def independent(records):
    rng = np.random.default_rng(8140)
    for k, (g, t, w) in ROWS.items():
        assert sum(w) == np.dot(w, np.arange(4)) == 0
        assert np.dot(w, g**np.arange(4)) == 0
        assert coefficients(k)[1] > 0
    assert np.array_equal(coefficients("gain4")[0], [-4, 8, -4])
    for name, x, off, cut in records:
        sigma = np.linalg.norm(off, axis=1)/np.sqrt(2*off.shape[-1])
        for offset in range(4):
            for half, y, z, n, frames in packets(x, off, cut, offset):
                pos = [i for i in range(offset, x.shape[-1]-3, 4)
                       if (i+3 < cut if half == "early" else i >= cut)]
                assert n == len(pos) and len(frames) >= 24
                ok = [i for i in pos if np.all(np.abs(x[:, i:i+4])/sigma[:, None] >= 5)]
                np.testing.assert_array_equal(frames, np.array(ok)//4)
                for data, q in [(x, y), (off, z)]:
                    a = np.stack([data[:, i:i+4] for i in ok])
                    np.testing.assert_allclose(np.exp(1j*q), a/abs(a), atol=1e-12)
                if offset:
                    continue
                draws = rng.normal(0, .057, (8, len(y), 3))
                for k in ROWS:
                    for when in ([0, 1, 2] if k == "gain4" else [None]):
                        out = evolve(y, k, D, draws, rng, when)
                        np.testing.assert_array_equal(out, decisions(y, k, D, draws, when))


def main():
    for source in ["plan", "implementation", "score_lock"]:
        for name, expected in json.loads((HERE/(source+".json")).read_bytes()).items():
            b = (HERE / name).read_bytes()
            if not name.endswith(".npz"):
                b = b.replace(b"\r\n", b"\n")
            assert hashlib.sha256(b).hexdigest() == expected, name
    independent(nancay())
    data = run(nancay())
    tables(data)
    assert not any(row["passed"] for row in data["sky"])
    assert [r["passes"] for r in data["injections"] if r["burst"] == "All"] == [0, 0, 64, 0]
    for b in ("B1", "B2", "B3"):
        rows = [r for r in data["rates"] if r["burst"] == b and r["half"] == "late"]
        for r in rows:
            assert r["both"] == r["positive"]+r["negative"]
            assert r["both"] <= min(r["first"], r["second"]) <= r["trials"]
            assert r["gross"] <= r["retained"]
        base = {r["method"]: r for r in rows if r["case"] == "pi/32"}
        assert base["gain4"]["both"] == dict(B1=498, B2=273, B3=176)[b]
        assert base["conjugate"]["both"] > base["gain4"]["both"]
        best = max(base[k]["retained"] for k in PASSIVE)
        acc = base["gain4"]["retained"]
        assert bool(acc >= .80 and acc-best >= .03) == (b == "B1")
    print("Verified 4-sample masks, wrapped dynamics, both signs, sky and 64 placements per burst.")


if __name__ == "__main__":
    main()
