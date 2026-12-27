"""Small deterministically generated fields for integration, gap and veto tests."""

from types import SimpleNamespace

import numpy as np

from aperture import assess, overlap


def movie(seconds=600, offset=0.0, common=False, gap=False):
    rng = np.random.default_rng(59)
    u = np.arange(4000) * 200.0 - 400065
    y, x = np.indices((21, 21))
    a = rng.normal(100.0, 1.0, size=(len(u), 21, 21))
    net = 1 - 0.2 * overlap(u, seconds)
    for cx, cy in [(10.0, 10.0), (4.0, 4.0), (4.0, 16.0), (16.0, 4.0), (16.0, 16.0)]:
        star = 35.0 * np.exp(-0.5 * ((x - cx) ** 2 + (y - cy) ** 2) / 0.75**2)
        a += star
        if cx == 10 or common:
            star = 35.0 * np.exp(-0.5 * ((x - cx - offset) ** 2 + (y - cy) ** 2) / 0.75**2)
            a += np.einsum("t,ij->tij", net - 1, star)
    q = np.zeros(len(u), int)
    if gap:
        q[np.argmin(abs(u))] = 8
    return {
        "x": 10.0,
        "y": 10.0,
        "time": 3000.0 + u / 86400,
        "quality": q,
        "flux": a,
        "error": np.ones_like(a),
    }


def test():
    nom = SimpleNamespace(btjd=3000.0, rank=1, loss=0.2)
    for d in (30, 200, 600):
        for phase in np.linspace(-100, 100, 21):
            window = overlap(np.arange(-1000, 1001, 200) + phase, d)
            assert np.isclose(200 * window.sum(), d)
    r, inj, _clip = assess(movie(), nom, 72)
    assert r["ok"] and r["temporal"] and r["confirmed"]
    assert abs(r["depth"] - 0.2) < 0.05 and r["centroid"] < 1.0
    assert r["above"] == 1 and r["ncomp"] == 3 and r["comparison_ok"]
    assert inj[-1]["recovered"] > inj[0]["recovered"]
    r, _, _ = assess(movie(gap=True), nom, 72)
    assert not r["ok"] and not r["confirmed"]
    r, _, _ = assess(movie(common=True), nom, 72)
    assert r["temporal"] and not r["comparison_ok"] and not r["confirmed"]
    r, _, _ = assess(movie(offset=1.5), nom, 72)
    assert r["centroid"] > 1.0 and not r["confirmed"]
    r, _, _ = assess(movie(seconds=30), nom, 72)
    assert not r["temporal"] and not r["confirmed"]
    print("Synthetic box, partial exposures, gap, common mode, displaced event and dilution pass.")


if __name__ == "__main__":
    test()
