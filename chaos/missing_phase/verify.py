"""Check the blank, the dynamics and the paired comparisons without any downloads."""
import hashlib
import json

import numpy as np

from replay import D, GAIN, HERE, POST, compare, evaluate, nancay, read


def check(new, ref):
    if isinstance(ref, dict):
        assert new.keys() == ref.keys()
        for key in ref:
            check(new[key], ref[key])
    elif isinstance(ref, float):
        np.testing.assert_allclose(new, ref, rtol=2e-10, atol=1e-12)
    else:
        assert new == ref


def direct(y, g, e, before, rng):
    n = y.shape[-1]
    result = []
    for sign in [1, -1]:
        a, b, c, x = rng.uniform(-np.pi, np.pi, (4, 1, n))
        # Neither the emitted value nor the detector output at j=2 is needed.
        p0 = np.exp(1j*(x+a+y[:, 0]))
        for j in range(3):
            if (g == -2 and j == 1) or (g == 1 and j == 0):
                x = x + sign*D
            x = (g*(x + before*e[:, j]) + c + (not before)*e[:, j]) % (2*np.pi)
            if j == 0:
                p1 = np.exp(1j*(x+a+b+y[:, 1]))
        p3 = np.exp(1j*(x+a+3*b+y[:, 2]))
        value = (p0**2*p1.conj()**3*p3).imag
        result.append(((value if g == -2 else -value) >= 0) == (sign == 1))
    return np.array(result)


def verify():
    for stage in ["plan", "implementation", "result_lock"]:
        for name, digest in json.loads((HERE/(stage+".json")).read_bytes()).items():
            b = (HERE / name).read_bytes()
            if not name.endswith(".npz"):
                b = b.replace(b"\r\n", b"\n")
            assert hashlib.sha256(b).hexdigest() == digest, name
    saved = json.loads((HERE/"results.json").read_bytes())
    check(evaluate(nancay()), saved)
    assert saved["joint"] == dict(shared=64, independent=0, ideal=64, alternating=1)
    rng = np.random.default_rng(1178)
    for name, x, off, cut in nancay():
        starts = np.arange(0, x.shape[-1]-3, 4)
        broken = x.copy()
        broken[:, 2::4] = np.nan
        for half, ix in [("early", starts[starts+3 < cut]), ("late", starts[starts >= cut])]:
            keep, r, blank = read(x, off, ix)
            ruined = read(broken, off, ix)
            for a, b in zip(ruined, (keep, r, blank)):
                np.testing.assert_array_equal(a, b)
            ref = saved[name][half]
            assert ref["retained"] == ref["four"] == len(keep) >= 24
            assert not ref["sky"]["passed"] and not ref["blank"]["passed"]
            assert not ref["reflected"]["passed"]
            y = np.angle(x[:, np.array([0, 1, 3])[:, None]+keep])
            for k, g in GAIN.items():
                epsilon = rng.normal(0, D, (2, 3, len(keep)))
                for before in [True, False]:
                    e = np.einsum("ijk,j->ik", epsilon, POST[k]) * (g if before else 1)
                    actual = direct(y, g, epsilon, before, rng)
                    predicted = compare((r if g == -2 else -r)+e, 4*D if g == -2 else 2*D)
                    np.testing.assert_array_equal(actual, predicted)
            for strength in ["primary", "short", "tiny", "large"]:
                q = ref[strength]
                assert q["twice"] == q["doubler"]
                assert q["gained"]-q["lost"] == q["doubler"]["correct"] - q["passive"]["correct"]
            a = ref["primary"]["doubler"]["accuracy"]
            b = ref["primary"]["passive"]["accuracy"]
            if half == "late":
                assert (a >= .9 and a - b >= .08) == (name in ["B1", "B2"])
                assert a - ref["conjugate"]["accuracy"] < .02
    print("Three-sample masks, absent third readings, wrapped dynamics and control counts verified.")


if __name__ == "__main__":
    verify()
