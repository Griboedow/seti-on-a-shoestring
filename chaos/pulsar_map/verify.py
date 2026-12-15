"""Offline replay of the archived reductions and, optionally, cached raw bytes."""
import sys
import json
import hashlib
import numpy as np
import pandas as pd
from ranges import HERE, FIELD, PLAN, FROZEN, STAGES, pin, longitude, load, acquire, T, COARSE, NU
from measure import score, choose, spin
from symbols import experiment
from shape import compare


def check(raw=False):
    pin("plan.json", PLAN)
    pin("lock.json", FROZEN)
    pin("outputs.json", ["symbols.py", "sensitivity.csv"] + [
        s+"_"+kind+".csv" for s in STAGES for kind in ("ranges", "coeff", "spin", "score")])
    r = json.loads((HERE/"forecast.json").read_text())
    assert r["bins"] == len(COARSE)*T and r["g"] in (-3, -2, 2, 3)
    assert np.isclose(r["mhz"], 438+20*NU.ravel()[r["bin"]], rtol=0, atol=1e-10)
    assert len(set(r["samples"])) == 64 and r["bin"] not in r["samples"]
    assert not np.isin(COARSE[np.array(r["samples"]+[r["bin"]])//T], r["excluded"]).any()
    assert 0 < r["eligible_pairs"] <= 4*r["ratio_bins"] <= 4*r["bins"]
    intervals, blocks, success = [], [], []
    for path in FIELD.glob("*_ranges.csv"):
        intervals.extend(pd.read_csv(path)[["first", "last"]].itertuples(index=False, name=None))
    for stage in STAGES:
        receipt = pd.read_csv(HERE/(stage+"_ranges.csv"))
        assert len(receipt) == 64 and receipt.sha256.str.fullmatch("[0-9a-f]{64}").all()
        for row, (name, start, n) in zip(receipt.itertuples(), acquire.jobs(stage, longitude()), strict=True):
            assert (row.name, row.first, row.last) == (name, 2*start, 2*(start+n)-1)
            assert 0 <= row.first < row.last < acquire.SIZE
            intervals.append((row.first, row.last))
            if raw:
                blob = (acquire.SCR/(name+".bin")).read_bytes()
                assert len(blob) == 2*n and hashlib.sha256(blob).hexdigest() == row.sha256
        sample = np.load(HERE/(stage+"_noise.npy"))
        assert hashlib.sha256(sample.tobytes()).hexdigest() == json.loads((HERE/"samples.json").read_text())[stage]
        assert sample.shape == (2, 32, 64) and np.isfinite(sample).all()
        df = pd.read_csv(HERE/(stage+"_coeff.csv"))
        u = np.array([df[key+"_i"]+1j*df[key+"_q"] for key in ["on", "off"]])
        assert u.shape == (2, 32)
        report = score(u, r)
        pd.testing.assert_frame_equal(pd.DataFrame([report]), pd.read_csv(HERE/(stage+"_score.csv")),
                                      check_exact=False, rtol=1e-9, atol=1e-10)
        success.append(report["passed"])
        if stage == "G":
            np.testing.assert_allclose([report["angle"], report["strength"]], [r["angle"], r["rival"]], atol=1e-9)
        sp = pd.read_csv(HERE/(stage+"_spin.csv"))
        assert sp.shape == (32, 3) and np.all(abs(sp.values) <= 2)
        blocks.append(sp.mean())
        if raw:
            x = load(stage, longitude())
            if stage == "G":
                refit = choose(x)
                for key in r:
                    np.testing.assert_allclose(refit[key], r[key], rtol=1e-6, atol=1e-6)
            np.testing.assert_allclose(x[:, :, r["bin"]], u, rtol=2e-5, atol=1e-3)
            np.testing.assert_allclose(x[:, :, r["samples"]], sample, rtol=2e-5, atol=1e-3)
            np.testing.assert_allclose(spin(x, r), sp, atol=1e-6)
            del x
    intervals.sort()
    assert all(a[1] < b[0] for a, b in zip(intervals, intervals[1:]))
    means = pd.DataFrame(blocks)
    detected = (means[["low", "high"]].mean() > 0).all() and (means["all"] > 0).sum() >= 2
    assert detected and success == [True, False, False]
    pd.testing.assert_frame_equal(experiment(), pd.read_csv(HERE/"sensitivity.csv"))
    pd.testing.assert_frame_equal(compare(), pd.read_csv(HERE/"shape.csv"))
    print("G/H/I disjoint, pulse present, map fails both forecasts, injections reproduced.",
          "Raw digests and discovery ranking verified." if raw else "Compact replay only.")


if __name__ == "__main__":
    check("--raw" in sys.argv)
