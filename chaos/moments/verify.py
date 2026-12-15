"""Audit the summaries, phase trimming and ideal limiting values without downloads."""
import numpy as np

from evaluate import (CASES, HERE, LAGS, NT, check_lock, gates, halves,
                      products, tent, totals)
from archive import read
from receiver import aligned, normalize


def numeric():
    rng = np.random.default_rng(74298)
    u = tent(100, 4097, rng)
    g = rng.normal(size=(100, 4098))
    memory = g[:, 1:] - (g[:, :-1]**2 - 1)/2
    for series, predicted in (
            ((u-.5)*np.sqrt(12), 25*np.sqrt(6)/128),
            ((np.sin(np.pi*u/2)**2-.5)*np.sqrt(8), .25),
            (memory/np.sqrt(1.5), 1/(3*np.sqrt(3)))):
        z = (series[:, 1:] + series[:, :-1])/2
        q, c1, c2, m = products(z[None], z[None])[0]
        np.testing.assert_allclose([q, c1/q, c2/q, m/q**1.5],
                                   [.5, .5, 0., predicted], atol=.02)
        reverse = z[:, ::-1]
        np.testing.assert_allclose(products(reverse[None], reverse[None])[0],
                                   [q, c1, c2, -m], atol=1e-12)
        print("Ideal simulation", q, c1/q, c2/q, m/q**1.5)
    assert gates(.5, .5, 0., .478) and not gates(.10, .5, 0., .478)
    assert not gates(.5, .5, .24, .478) and not gates(.5, .5, 0., .15)
    for lag in LAGS:
        x = rng.normal(size=(4, NT))
        a, b = halves(x, lag)
        assert a.shape == b.shape == (4, NT//(2*lag)-1, lag-1)
        prior = aligned(x, lag)[..., :-1]
        np.testing.assert_allclose(normalize(prior.reshape(4, -1)),
                                   normalize((a+b).reshape(4, -1)), atol=1e-12)
        np.testing.assert_allclose(products(a, b), products(b, a), atol=1e-12)


def audit():
    check_lock()
    rows = read(HERE / "trials.csv")
    cases, identities = set(CASES), set()
    for r in rows:
        t = int(r["tile"])
        case = (r["model"], float(r["rms"]))
        key = (r["star"], t, case)
        assert key not in identities and case in cases
        identities.add(key)
        assert 0 <= t < 32 and int(r["lag"]) == LAGS[t % 4]
        flags = []
        for p in ("on1", "on2", "off1", "off2"):
            assert 3 <= int(r[p+"_n"]) <= 4
            values = [float(r[p+"_"+k]) for k in ("q", "rho1", "rho2", "D")]
            hit = gates(*values)
            assert hit == int(r[p+"_passed"])
            flags.append(hit)
        assert int(r["covered"]) == 1
        assert int(r["shape"]) == int(flags == [1, 1, 0, 0])
        assert int(r["pair"]) in (0, 1) and int(r["both"]) == int(r["shape"])*int(r["pair"])
    assert len(identities) == 192*len(cases)
    assert len({r["star"] for r in rows}) == 6
    expected = [{k: str(v) for k, v in r.items()} for r in totals(rows)]
    assert read(HERE / "counts.csv") == expected
    print("Verified", len(rows), "fixed decisions and all summary cells.")


if __name__ == "__main__":
    numeric()
    audit()
