"""Offline checks for winding summaries, circular geometry and lost time order."""
import argparse
from collections import Counter
import csv
import json

import numpy as np

import winding as w


def read(name):
    with (w.HERE / name).open(newline="") as f:
        return list(csv.DictReader(f))


def circular_checks():
    # The arc crosses the zero of the chart. The fourth point is an outlier.
    z = np.deg2rad([358., 0., 2., 180.])
    radius, center = w.shortest(z, .75)
    np.testing.assert_allclose(np.degrees(radius), 2., atol=1e-10)
    assert abs(np.sin(center/2)) < 1e-12
    x = (np.arange(640)+.5)*w.TAU/640
    for g in [-2, 2]:
        y = (g*x + .37) % w.TAU
        assert abs(w.cells(x, y, g, 64, 0).mean()) > 1-1e-12
        assert abs(w.cells(x, y, -g, 64, 0).mean()) < 1e-12
        assert abs(w.cells(x, -y, -g, 64, 0).mean()) > 1-1e-12
        assert w.shortest(y-g*x)[0] < 1e-12
        # The four-read integer invariant removes arbitrary constant and drift.
        weights = np.array([-g, 2*g+1, -g-2, 1])
        assert (weights[2] == 0) == (g == -2)
        nu = np.array([-.018, .027, .046])
        for kick in [-np.pi/32, np.pi/32]:
            states = [1.01]
            for j in range(3):
                states.append((g * (states[-1] + kick*(j == 1)) + .711 + nu[j]) % w.TAU)
            obs = (np.array(states) + 2.12 - .277*np.arange(4)) % w.TAU
            ideal = -2*g*kick + nu @ [1, -2, 1]
            assert abs(np.exp(1j*(weights @ obs - ideal))-1) < 1e-12


def time_order():
    # Check every cyclic start, with no phase wrapping required at these values.
    for pattern, count, square in [("00010111", 7, 3), ("00110011", 4, 5)]:
        u = np.array([int(c) for c in pattern])
        assert Counter(zip(u, np.roll(u, -1))) == {(i, j): 2 for i in [0, 1] for j in [0, 1]}
        r = 2*u - 3*np.roll(u, -1) + np.roll(u, -3)
        assert np.mean(r*r) == square
        assert np.sum(abs(r)*np.pi/20 < np.pi/8) == count


def summary_checks():
    for name in ["parser.json", "lock.json"]:
        for key, sha in json.loads((w.HERE / name).read_text()).items():
            assert w.sha(key) == sha
    plan = json.loads((w.HERE / "plan.json").read_text())
    assert plan["protocol.md"] == w.sha("protocol.md")
    geometry = json.loads((w.HERE / "geometry.json").read_text())
    scores, widths = read("strength.csv"), read("width.csv")
    assert len(scores) == 162 and len(widths) == 36
    for panel, year, page, key, size, rect in w.PANELS:
        info = geometry[panel]
        assert info["image"] == key and tuple(info["pixels"]) == size
        assert (info["transform"][3] < 0) == (year == "2008")
        assert 0 < info["kept"] <= info["all_ink"]
        for axes in (["frame"] if year == "2006" else ["ticks", "frame"]):
            dx, dy = info[axes]["deg_per_pixel"]
            for n in [32, 64, 128]:
                def match(v):
                    return v["panel"] == panel and v["axis"] == axes and int(v["cells"]) == n
                s = {int(v["g"]): float(v["strength"]) for v in scores if match(v)}
                assert set(s) == set(range(-4, 5))
                assert min(int(v["occupied"]) for v in scores if match(v)) >= .75*n
                assert s[2] >= .7 and s[2] - max(s[k] for k in s if k != 2) >= .2
                a = {int(v["g"]): v for v in widths if match(v)}
                assert float(a[-2]["ink_deg"]) > 179
                v = a[2]
                theta, eps = float(v["ink_deg"]), 2*(2*dx+dy)
                np.testing.assert_allclose([float(v[k]) for k in ["two_px_deg", "lower_deg", "upper_deg"]],
                                           [eps, theta-eps, theta+eps], atol=1e-7)
                assert float(v["centers_deg"]) >= float(v["cover95_deg"])
                for threshold in [5.625, 11.25]:
                    assert min(float(v["lower_deg"]), float(v["cover95_deg"])) > threshold


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--raw", action="store_true", help="repeat PDF reductions from local scratch")
    mode.add_argument("--fetch", action="store_true", help="fetch any missing papers and repeat")
    args = p.parse_args()
    circular_checks()
    time_order()
    summary_checks()
    print("Verified circular tests, equivalent pair counts, axis metadata, candidate scores and width gates.")
    if args.raw or args.fetch:
        w.run(args.fetch)
        print("Recomputed all aggregates from both original PDF files.")
