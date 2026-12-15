"""Offline checks for the Wagemakers Figure 5 digitization."""
import argparse
import hashlib
import json

import numpy as np

import traces as tr


def compact_checks():
    hashes = json.loads((tr.HERE / "extraction_lock.json").read_text())
    for name, expected in hashes.items():
        data = (tr.HERE / name).read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(data).hexdigest() == expected, name

    report = json.loads(tr.SUMMARY.read_text())
    assert report["pdf_sha256"] == tr.PDF_SHA
    limits = {"time": 31e-6, "top": 30e-6, "middle": 25e-6, "bottom": 0.00017}
    for name, limit in limits.items():
        ax = report["axes"][name]
        x, y = np.array(ax["ticks"]), np.array(ax["labels"])
        assert np.all(np.diff(x) > 0) and np.all(np.diff(y) > 0)
        np.testing.assert_allclose(np.polyfit(x, y, 1), [ax["slope"], ax["offset"]],
                                   rtol=1e-10, atol=1e-12)
        assert np.max(abs(x * ax["slope"] + ax["offset"] - y)) < limit
    assert {k: v["vertices"] for k, v in report["traces"].items()} == {
        "ma": 1679, "mb": 1537, "blue_copy": 1679, "red_copy": 1537,
        "blue": 1752, "red": 1752, "difference": 1753}
    for (panel, color), name in tr.KEYS.items():
        entry = report["traces"][name]
        assert (panel, color) == (entry["panel"], entry["color"])
        np.testing.assert_allclose(entry["support_s"], [2.44, 3.14], atol=6e-5, rtol=0)
    # Synthetic step trains include a shift, extra transitions and a polarity flip.
    test = np.array([[0, 0], [1, 0], [2, 1], [4, 1], [5, 0], [6, 0]], dtype=float)
    np.testing.assert_array_equal(tr.edges(test), [1.5, 4.5])
    shifted = test.copy()
    shifted[1:5, 0] += .125
    d = tr.compare(test, shifted)
    assert d["mean_signed_us"] == 125000 and d["unequal_ms"] == 250
    inverse = test * [1, -1]
    assert not tr.compare(test, inverse)["same_directions"]
    extra = test.copy()
    extra[1:3, 1] = [1, 0]
    assert not tr.compare(test, extra)["same_directions"]
    return report


def local_checks(data, report):
    for a in data.values():
        assert np.isfinite(a).all() and np.all(np.diff(a[:, 0]) > 0)
    for name, other, count in [("ma", "blue_copy", 31), ("mb", "red_copy", 28)]:
        crossings = []
        for v in [data[name], data[other]]:
            t, y = v.T
            levels = np.unique(y)
            assert len(levels) == 2
            # Reconstruct midpoint crossings independently from a level threshold.
            i = np.flatnonzero((y[1:] > levels.mean()) != (y[:-1] > levels.mean()))
            assert len(i) == count
            crossings.append((t[i] + t[i + 1]) / 2)
            np.testing.assert_array_equal(tr.edges(v), crossings[-1])
        a, b = crossings
        assert np.all((b > a) & (b - a < 0.00015))
        assert np.all(b[:-1] < a[1:])
        d = report["duplicates"][name]
        assert d == tr.compare(data[name], data[other])
        # Each mismatched interval is disjoint for these two traces.
        np.testing.assert_allclose(np.sum(b - a) * 1000, d["unequal_ms"], atol=1e-7, rtol=0)
        assert d["same_ends"] and d["same_directions"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="require local PDF and NPZ, re-extract")
    args = parser.parse_args()
    saved = compact_checks()
    if args.full or tr.CACHE.exists():
        cached = tr.load()
        local_checks(cached, saved)
        print("Verified cached coordinates and duplicate edges")
    if args.full:
        fresh, summary = tr.extract(tr.source(False))
        tr.check_report(summary)
        for key in fresh:
            np.testing.assert_allclose(fresh[key], cached[key], rtol=0, atol=1e-12)
        print("Verified PDF and re-extracted all seven paths offline")
    print("Verified hashes, axis fits, path inventory and synthetic edges")
