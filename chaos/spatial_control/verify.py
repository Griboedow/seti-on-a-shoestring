"""Audit the archived summaries and independent identities without the source archive."""
import cmath
import csv
import hashlib
import itertools
import json
import math
import sys

import numpy as np

from model import (ANGLES, HERE, N, RHO, T, check_moments, field, geometry,
                   grid, lock, metrics, paths, prediction, schedule)


def stored(name):
    with (HERE / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def scalar_paths(geo):
    """Direct feed, outgoing field and all bit flips without matrix shortcuts."""
    src = [(0., 0., 1.15), (.57, 0., .75)][geo]
    reference = []
    for angle in ANGLES:
        phi = math.radians(angle)
        rx = ((.34, 0.)[geo], 3*math.sin(phi), 3*math.cos(phi))
        coeff = []
        for j in range(768):
            x = -.837 + .054*(j//24)
            y = -.621 + .054*(j % 24)
            d, r = math.dist(src, (x, y, 0)), math.dist(rx, (x, y, 0))
            k = 2*math.pi*2.47e9/3e8
            feed = cmath.exp(-1j*k*d)/d * math.hypot(y, src[2])/d * src[2]/d
            coeff.append(feed * cmath.exp(-1j*k*r)/r * rx[2]/r * 1.8/68)
        reference.append(coeff)
    m = geometry(geo)
    np.testing.assert_allclose(reference, m["g"], atol=1e-13, rtol=0)
    code = np.array([int(z.real < 0) for z in reference[0]])
    np.testing.assert_array_equal(code, m["code"])
    rates = np.array([.683, cmath.rect(.8315, math.radians(-150))])
    direct = np.array(reference) @ rates[code]
    np.testing.assert_allclose(direct, m["focus"], atol=1e-11, rtol=0)
    losses = []
    for j in range(N):
        alt = code.copy()
        alt[j] ^= 1
        losses.append(abs(direct[0]) - abs(np.dot(reference[0], rates[alt])))
    np.testing.assert_allclose(losses, m["loss"], atol=1e-12, rtol=0)
    np.testing.assert_array_equal(np.array(losses) > max(losses)/2, m["fixed"])
    # Reflection across the y=0 plane must only reverse each run of 24 elements.
    mirror = paths(geo, -np.array(ANGLES)).reshape(3, 32, 24)[:, :, ::-1]
    np.testing.assert_allclose(mirror.reshape(3, N), m["g"], atol=1e-13, rtol=0)
    return m


def synthetic():
    # Enumerate four small free cells, including unequal counts in the mixture.
    m = dict(a=np.array([.4+.3j]), b=np.array([[.2, -.1j, .7j, -.05+.1j]]))
    signs = np.array(list(itertools.product([-1, 1], repeat=4))).T
    for totals in [None, (0,), (-2, 0, 4)]:
        z = signs if totals is None else signs[:, np.isin(signs.sum(axis=0), totals)]
        h = m["a"][:, None] + m["b"] @ z
        q = None if totals is None else z.mean(axis=0)
        np.testing.assert_allclose(prediction(m, q), metrics(h, m["a"])[:, 0], atol=1e-13)
    # Zero symbols fail, two unit phasors are inside and one is outside.
    example = np.array([[0, 1, np.exp(.1j), 1j]])
    assert metrics(example, np.ones(1))[0, 1] == .5


def audit():
    lock()
    for name, digest in json.loads((HERE / "results.json").read_text()).items():
        payload = (HERE / name).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(payload).hexdigest() == digest
    synthetic()
    np.testing.assert_allclose(grid()[[0, 1, 24, -1]],
                               [[-.837, -.621, 0], [-.837, -.567, 0],
                                [-.783, -.621, 0], [.837, .621, 0]], atol=1e-13)
    s = schedule()
    # Explicitly check all selected rows, including rows removed by either mask.
    f = s.astype(float)
    np.testing.assert_array_equal(f @ f.T, T*np.eye(N))
    masks = stored("masks.csv")
    checks = {r["method"]: r for r in stored("checks.csv")}
    rows = {(r["method"], r["geometry"], int(r["angle"])): r for r in stored("summary.csv")}
    assert len(rows) == 36 and len(checks) == 6 and len(masks) == 2
    for i, label in enumerate("AB"):
        m = scalar_paths(i)
        for k, v in m["meta"].items():
            if k == "geometry":
                assert masks[i][k] == label
            else:
                np.testing.assert_allclose(float(masks[i][k]), v, atol=1e-10, rtol=0)
        h = field(m, s[~m["fixed"]])
        check_moments(m, h)
        # Compare actual reflected fields for a small set of slots with the affine model.
        for t in (0, 137, T-1):
            code = np.where(m["fixed"], m["code"], (1-s[:, t])//2)
            np.testing.assert_allclose(m["g"] @ RHO[code], h[:, t], atol=1e-12)
        p = metrics(h, m["a"])
        for j, angle in enumerate(ANGLES):
            for name in checks:
                row = rows[name, label, angle]
                for metric in ("c", "s"):
                    lo, med, hi = [float(row[metric+"_"+part]) for part in ("min", "median", "max")]
                    assert 0 <= lo <= med <= hi <= 1+1e-12
                    if name == "focus":
                        assert lo == hi == 1
                if name in ("iid", "balanced", "paley"):
                    q = np.zeros(1) if name == "balanced" else None
                    np.testing.assert_allclose(float(row["analytic_c"]), prediction(m, q)[j],
                                               atol=1e-10, rtol=0)
            row = rows["paley", label, angle]
            np.testing.assert_allclose([float(row[k]) for k in ("c_median", "s_median")],
                                       p[j], atol=1e-10, rtol=0)
    for name, record in checks.items():
        for key in ["match_c", "match_s", "match_both", "gaps_above_30"]:
            assert 0 <= int(record[key]) <= int(record["trials"])
        for key in ("c", "s"):
            worst = max(abs(float(rows[name, g, a][key+"_"+end]) -
                            float(rows["supplied", g, a][key+"_median"]))
                        for g in "AB" for a in ANGLES for end in ("min", "max"))
            np.testing.assert_allclose(worst, float(record["max_abs_"+key]), atol=1e-10, rtol=0)
            assert (worst <= .03) == (record["match_"+key] == record["trials"])
    print("Verified both geometries, masks, conditional moments, deterministic schedule and summaries.")


if __name__ == "__main__":
    audit()
    if "--replay" in sys.argv:
        import experiment
        experiment.run()
