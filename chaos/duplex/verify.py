"""Check compact summaries and synthetic data, optionally re-extract the full figure."""
import argparse
import hashlib
import json

import numpy as np

import joint
import levels
import timing
import traces
from verify_extraction import compact_checks, local_checks


def get(path):
    return json.loads((traces.HERE / path).read_text())


def compare(a, b):
    if isinstance(b, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    elif isinstance(b, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            compare(x, y)
    elif isinstance(b, float):
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=1e-10)
    else:
        assert a == b


def check_measures(d):
    for item in [*d.values(), *d["states"].values()]:
        if "n" not in item:
            continue
        n = item["n"]
        assert 0 < n <= 1040
        assert item["digital_errors"] - item["analog_errors"] == item["rescued"] - item["lost"]
        assert max(item["errors"]) <= item["joint_errors"] <= sum(item["errors"])
        assert item["count_disagreements"] >= item["rescued"] + item["lost"]
        m = np.array(item["mse"])
        u = np.array(item["mean"])
        np.testing.assert_allclose(item["sum_mse"], m.sum() + 2 * item["cross"], atol=1e-14)
        np.testing.assert_allclose(item["ratio"] ** 2 * m.sum(), item["sum_mse"], atol=1e-14)
        r = (item["cross"] - np.prod(u)) / np.sqrt(np.prod(m - u**2))
        np.testing.assert_allclose(r, item["r"], atol=2e-13)
    for keys in [("first", "second"), ("equal", "different"), tuple(d["states"])]:
        parts = [d[k] if k in d else d["states"][k] for k in keys]
        sizes = np.array([s["n"] for s in parts])
        assert sizes.sum() == d["stable"]["n"] == 727
        for field in ("mse", "mean", "sum_mse", "cross"):
            np.testing.assert_allclose(np.average([s[field] for s in parts], weights=sizes, axis=0),
                                       d["stable"][field], atol=1e-13)
        for field in ("errors", "analog_errors", "digital_errors", "joint_errors"):
            np.testing.assert_array_equal(np.sum([s[field] for s in parts], axis=0), d["stable"][field])
    a = np.array(d["confusion"]["joint"])
    assert np.array_equal(a.sum(1), [527, 81, 54, 65])
    assert np.min(np.diag(a) / a.sum(1)) > .75
    for bit, panel in zip((2, 1), ("blue", "red")):
        val = ((np.arange(4) & bit) > 0).astype(int)
        for i, ids in enumerate([np.arange(4), np.array([0, 3]), np.array([1, 2])]):
            c = np.array([[a[np.ix_(ids[val[ids] == k], val == j)].sum() for j in (0, 1)]
                          for k in (0, 1)])
            assert (np.diag(c) / c.sum(1)).mean() >= [.85, .8, .8][i]
            if not i:
                np.testing.assert_array_equal(c, d["confusion"][panel])
    for key in ("analog", "digital"):
        table = np.array(d["confusion"][key])
        assert table.sum() == a.sum()
        assert table.sum() - table.trace() == d["stable"][key + "_errors"]
    s = d["stable"]
    assert s["r"] > -.5 and s["ratio"] > .7 and s["shifts_beaten"] == 721
    assert (s["analog_errors"], s["digital_errors"]) == (12, 4)
    assert d["runs"]["n"] == 31 and not d["runs"]["joint_errors"]
    assert d["opposite"]["ratio"] < 1e-12
    assert d["opposite"]["analog_errors"] == 0 and d["independent"]["analog_errors"] == 152
    assert d["full"]["n"] == 1040 and d["full"]["joint_errors"] == 97


def check_timing(t, z):
    for item in [t[k] for k in ("nominal", "blue", "red", "pooled", "commands")] + [
            z[k] for k in ("original", "transfer", "minus", "plus", "trained")]:
        tab = np.array(item["joint"])
        assert tab.shape == (4, 4)
        np.testing.assert_allclose(np.trace(tab) / tab.sum(), item["agreement"])
        for j in range(2):
            a = tab.reshape(2, 2, 2, 2).sum(axis=(1-j, 3-j))
            np.testing.assert_allclose((a.diagonal() / a.sum(1)).mean(), item["recall"][j])
    assert t["pooled"]["joint"] == z["original"]["joint"]
    assert t["pooled"]["timing"] and not t["pooled"]["pass_all"]
    assert t["pooled"]["hz"] == 106.13 and t["pooled"]["near"] == [19, 22]
    assert t["nominal"]["near"] == [7, 6]
    for key in ("smooth", "raw"):
        a = t[key]
        for k in ("both", "all", "blue", "red"):
            assert np.sum(a[k]["joint"]) == a[k]["n"]
        np.testing.assert_allclose(a["coverage"], np.sum(a["both"]["joint"], axis=1) /
                                   np.sum(a["all"]["joint"], axis=1))
        assert not a["pass_all"]
    assert [np.trace(z[k]["joint"]) for k in ("original", "transfer", "minus", "plus")] == [27, 44, 43, 44]
    assert z["leader"] == 0 and np.allclose(z["transfer"]["threshold"], np.mean(t["levels"][0]))
    assert t["controls"] == timing.controls()
    flag = np.array([True, True, False, True, True, True, True])
    pair = np.array([[0, 1]] * 4 + [[1, 1]] * 3)
    np.testing.assert_array_equal(np.flatnonzero(joint.midpoints(flag, pair)), [1, 3, 5])
    assert timing.match(np.array([.31, .315]), np.array([.31, .311]))["matched"] == 1
    assert levels.limit(np.array([1., 1., 2.]), np.array([0, 1, 1]))["minimum"] == 1


def main(raw):
    saved = compact_checks()
    for path in ["plan.json", "timing_plan.json", "levels_plan.json", "readout_lock.json"]:
        for filename, sha in get(path).items():
            b = (traces.HERE / filename).read_bytes().replace(b"\r\n", b"\n")
            assert hashlib.sha256(b).hexdigest() == sha, filename
    d, t, z = [get(k + ".json") for k in ("joint", "timing", "levels")]
    check_measures(d)
    check_timing(t, z)
    if raw:
        data, report = traces.extract(traces.source(False))
        traces.check_report(report)
        local_checks(data, saved)
        if traces.CACHE.exists():
            for name, a in traces.load().items():
                np.testing.assert_allclose(data[name], a, rtol=0, atol=1e-12)
        compare(joint.audit(data), d)
        compare(timing.audit(data), {k: v for k, v in t.items() if k != "controls"})
        compare(levels.analysis(data), z)
        print("Verified original artwork, both local readouts, asynchronous guards and thresholds.")
    print("Verified calibration, confusion matrices, covariance, predicted edges and 128 controls.")


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--raw", action="store_true", help="Repeat from the cached manuscript")
    main(arg.parse_args().raw)
