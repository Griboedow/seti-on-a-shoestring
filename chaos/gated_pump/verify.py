"""Verify the comparison offline. Optional full replay reads only the pinned PDF."""
import argparse
import hashlib
import json

import numpy as np

import measure as m
import repeated


def load(name):
    return json.loads((m.HERE / name).read_bytes())


def check_digests():
    for lock in ("plan.json", "reduction.json", "repeat_lock.json", "result_lock.json"):
        for key, digest in load(lock).items():
            data = (m.HERE / key).read_bytes().replace(b"\r\n", b"\n")
            assert hashlib.sha256(data).hexdigest() == digest, key


def synthetic():
    # Plateaus, two opposite branches, a phase wrap and an arbitrary drawing offset.
    leg = np.linspace(-.4, .4, 161)
    voltage = np.repeat(np.r_[leg, leg[-2::-1], leg[1:]], 2)
    labels, info = m.direction(voltage)
    assert info["turns"] == 2 and info["gaps"] == 0
    phase = np.where(labels == 1, .95, -.95) + 4.77
    for interp in (False, True):
        diff, _ = m.margins(voltage, phase, labels, interpolate=interp)
        np.testing.assert_allclose(diff, .1, atol=1e-12)
    # Deleting one leg around zero must leave uncovered bins.
    keep = (abs(voltage) > .09) | (labels == 1)
    x = voltage[keep]
    signs, info = m.direction(x)
    assert info["gaps"] == 1
    reverse, _ = m.direction(x[::-1])
    assert np.array_equal(reverse[::-1], -signs)
    d, _ = m.margins(x, np.where(signs == 1, .9, 0), signs)
    row = m.widths(d)
    assert row["missing"] > 0 and row["central"] == 0
    np.testing.assert_allclose(row["missing"] + row["width"], .8)


def recount(data, report):
    assert data["source_sha256"] == m.SHA and set(data["series"]) == set(m.COLORS.values())
    for axes in data["axes"].values():
        for key, values, tol in (("phase", [0, 2, 4, 6], .002), ("gate", [-.3, 0, .3], .001)):
            a = axes[key]
            residual = np.max(abs(a["slope"]*np.array(a["ticks"])+a["offset"]-values))
            assert residual < tol and abs(residual-a["max_residual"]) < 1e-9
    full, clipped = 0, 0
    for period, series in data["series"].items():
        for panel, trace in series.items():
            order = trace["order"]
            assert order["turns"] >= 2 and order["min_turn_V"] > .37
            assert order["up"] + order["down"] + order["skipped"] == order["full"]
            full += order["full"]
            clipped += order["clipped"]
            for name in ("nearest", "interpolated", "fine", "with_edges"):
                assert len(trace[name]) == (160 if name == "fine" else 80)
                assert all(x is None or 0 <= x <= 1 for x in trace[name])
            # Independent integer-bin count, including adjacent bins around zero.
            sep = np.array(trace["nearest"], dtype=float)
            assert np.all(np.isfinite(sep)) and max(trace["max_distance_V"]) <= .04
            passing = sep >= .5
            failures = np.flatnonzero(~passing)
            lo = max([-1]+[i for i in failures if i < 40])
            hi = min([80]+[i for i in failures if i >= 40])
            center = (hi-lo-1)/100 if lo < 39 and hi > 40 else 0
            row = report["nearest"][period][panel]
            assert row == dict(width=np.count_nonzero(passing)/100, central=center, missing=0)
    assert (full, clipped) == (56459, 2224)
    assert report == m.scores(data)
    for trial in report.values():
        slow, fast = trial["67"], trial["0.33"]
        assert slow["difference_V"][0] >= .1
        assert fast["difference_V"][0] >= .1 and not trial["passed"]


def independent_nearest(data):
    """Direct search on individual marker coordinates without interpolation or sorting."""
    groups = m.squares(m.source(False), data["axes"])
    for (panel, period), rows in groups.items():
        a = np.array(rows)
        gate, phase = a[a[:, 2] == 1, :2].T
        direction = []
        for i, x in enumerate(gate):
            neighbors = []
            for step in (-1, 1):
                j = i + step
                while 0 <= j < len(gate) and gate[j] == x:
                    j += step
                if 0 <= j < len(gate) and abs(gate[j]-x) <= .04:
                    neighbors.append(step*np.sign(gate[j]-x))
            direction.append(np.sign(sum(neighbors)))
        direction = np.array(direction)
        expected = data["series"][period][panel]["nearest"]
        for ix, center in enumerate(np.arange(-395, 400, 10)/1000):
            pair = []
            for sign in (-1, 1):
                eligible = direction == sign
                distance = abs(gate[eligible]-center)
                assert distance.min() <= .04
                pick = min(gate[eligible][distance == distance.min()])
                angles = phase[eligible & (gate == pick)]*np.pi
                pair.append(np.arctan2(np.sin(angles).sum(), np.cos(angles).sum()))
            distance = abs((pair[1]-pair[0]+np.pi) % (2*np.pi)-np.pi) / np.pi
            assert abs(distance-expected[ix]) < 5.1e-9


def audit_repetitions(record):
    for panel in m.PANELS:
        row = record[panel]
        t = row["separation_pi"]
        assert len(t) == 5 and all(len(r) == 10 for r in t)
        assert sum(d is not None for r in t for d in r) == row["covered"]
        counts = [sum(d is not None and d >= .5 for d in column) for column in zip(*t)]
        assert counts == row["passing_per_bin"] and sum(n >= 4 for n in counts) == row["recurring"]
    assert (record["on"]["recurring"] >= 6 and record["off"]["recurring"] == 0) == record["passed"]
    assert record["on"]["covered"] == sum(record["on"]["passing_per_bin"]) == 34
    assert record["off"]["covered"] == 50 and not any(record["off"]["passing_per_bin"])


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="Read cached PDF and verify every margin.")
    parser.add_argument("--fetch", action="store_true", help="Fetch the PDF if needed, then replay.")
    args = parser.parse_args()
    check_digests()
    synthetic()
    data = load("margins.json")
    recount(data, load("scores.json"))
    audit_repetitions(load("repeated.json"))
    print("Verified 10 plotted series, seven comparisons, forecast and recurrence check.")
    if args.raw or args.fetch:
        assert m.extract(fetch=args.fetch) == data
        assert repeated.replay() == load("repeated.json")
        independent_nearest(data)
        print("Verified all extraction outputs and independently matched 800 primary distances.")


if __name__ == "__main__":
    main()
