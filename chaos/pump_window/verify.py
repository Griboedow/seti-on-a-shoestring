"""Recompute the selection, independent packet scores, drift and stream summaries."""
import argparse
import hashlib
import json

import numpy as np
from scipy.linalg import expm

from physics import HERE, W, D, matrix, wrap, metrics, measure
from sweep import settings, rank
from validate import selection, BASE, COUNT


def get(stem):
    return json.loads((HERE/(stem+".json")).read_bytes())


def check_files():
    for stage in ("plan", "design", "forecast", "validation_plan", "result_lock"):
        for name, digest in get(stage).items():
            data = (HERE / name).read_bytes()
            if not name.endswith(".npz"):
                data = data.replace(b"\r\n", b"\n")
            assert hashlib.sha256(data).hexdigest() == digest, name
    rows = get("grid")
    assert len(rows) == 64 and get("choice")["winner"] == rank(rows)
    assert selection() == (8, 2., 1.5)
    assert sum(x["coverage"] >= .95 and x["gross"] >= .91 for x in rows) == 34
    assert sum(x["nonfinite"] for x in rows) == 0
    assert {(x["s"], x["a"], x["k"]) for x in rows} == set(settings())
    for item in rows:
        np.testing.assert_allclose(item["coverage"]*item["given"], item["gross"])
        assert item["available"] == item["coverage"]*8192
    for s, a, k in settings():
        for sign in (-1, 0, 1):
            b, x, y, _ = matrix((s, a, k), sign)
            for m, f, u, loss in [(b, W, W+sign*.995*D/(4*s), 0.),
                                  (x, W, W, 1.6*a/s), (y, 2*W, 2*W, 1.6*a/s)]:
                ref = expm(np.array([[0, f], [-u**2/f, -loss]])*4*s)
                np.testing.assert_allclose(ref, m, atol=1e-11, rtol=2e-10)


def endpoints(data, key, saved):
    z0, z1, z3, fine = [data[key+"_"+s] for s in ("z0", "z1", "z3", "refined")]
    for cut, name in [(.1, "primary"), (.5, "strict")]:
        d = metrics(z0, z1, z3, cut)
        for k, v in d.items():
            np.testing.assert_allclose(v, saved[name][k], atol=1e-10, rtol=1e-10)
    r, keep = measure(z0, z1, z3)
    err = np.max(abs(wrap(r[:, ::32]-fine))[keep[:, ::32]])
    assert err < .002 and abs(err-saved["refinement"]) < 1e-12
    # Alternative wrapped sign integral using its damped Fourier series.
    a = (r[1:]*np.array([[1], [-1]]))
    p = sum(np.sin(n*a)*np.exp(-7*(np.pi/64*n)**2)/n for n in range(1, 81, 2))
    np.testing.assert_allclose(((.5 + 2*p/np.pi)*keep[1:]).mean(), saved["primary"]["gross"],
                               atol=1e-12)
    stream = saved["stream"]
    assert len(stream["rows"]) == 32
    rng = np.random.default_rng(3248)
    for i, row in enumerate(stream["rows"]):
        assert row["index"] == i and row["positive"] == rng.integers(2, size=COUNT).sum()
        assert 0 <= row["correct_clean"] <= row["available"] <= COUNT
        assert 0 <= row["gross"] <= row["available"]/COUNT + 1e-12
    for k in ("gross", "amplitude_noise", "available"):
        mean = np.mean([r[k] for r in stream["rows"]])
        np.testing.assert_allclose(mean/COUNT if k == "available" else mean,
                                   stream["coverage" if k == "available" else k])
    np.testing.assert_allclose(stream["rows"][-1]["gross"]-stream["rows"][0]["gross"], stream["change"])
    for stage in ("primary", "stream"):
        met = saved[stage]["coverage"] >= .95 and saved[stage]["gross"] >= .91
        assert met == (key == "selected")
    if key == "selected":
        for test in saved["stretch"]:
            values = np.array(test["means"])
            assert len(values) == test["valid"] >= 192
            assert np.sum(values > 0) == test["positive"] == 256
            np.testing.assert_allclose(np.percentile(values, [5, 50, 95]), test["percentiles"])
        med = [v["percentiles"][1] for v in saved["stretch"]]
        assert min(med) > .3 and abs(med[1]-med[0]) < .05


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--full", action="store_true", help="Run the independent adaptive CPU comparison")
    opts = arg.parse_args()
    check_files()
    with np.load(HERE/"packets.npz", allow_pickle=False) as data:
        for name, cfg in [("selected", selection()), ("original", BASE)]:
            endpoints(data, name, get("validation")[name])
            if opts.full:
                from adaptive import audit
                print(name, "DOP853 discrepancy", audit(data, name, cfg))
    print("Verified 64 parameter rows, phase propagation summaries, stream counts and growth estimates.")


if __name__ == "__main__":
    main()
