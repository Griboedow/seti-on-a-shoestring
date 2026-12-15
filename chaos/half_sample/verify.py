"""Audit the two calibrations offline, including replay against shape_trials.csv."""
import json
from collections import defaultdict

import numpy as np

from challenge import KINDS, hashes
from receiver import (BASE, BASIC, HERE, LAGS, METHODS, aligned, digest, fold, inverse,
                      moments, read, totals, waveform)


def numerics():
    rng = np.random.default_rng(16)
    z = rng.normal(size=(4, 2048))
    # Circular two-sample mixing annihilates this component.
    alternating = (-1.)**np.arange(2048)
    np.testing.assert_allclose(inverse(z + alternating), inverse(z), atol=1e-12)
    for lag in LAGS:
        x = waveform(lag, [357, lag], "tent")
        avg = aligned(x, lag)
        np.testing.assert_allclose(avg.mean((1, 2)), 0, atol=1e-12)
        np.testing.assert_allclose(avg.std((1, 2)), 1)
        np.testing.assert_allclose(waveform(lag, [357, lag], "inverted"), -x)
        m = moments(avg)
        rev = moments(avg[..., ::-1])
        np.testing.assert_allclose(m[:, 3]-m[:, 4], rev[:, 4]-rev[:, 3], atol=1e-12)
        assert np.median(fold(x)) > .5 and np.median(fold(x[:, ::-1])) < 0


def key(r):
    return r["star"], r["tile"], r["model"]


def check_tables(model):
    prior = {key(r): r for r in read(BASE / "shape_trials.csv")
             if float(r["rms"]) == 1 and float(r["offset"]) == .5}
    assert len(prior) == 128
    training = set()
    for data, summary, count in (("training", "train_counts", 192), ("trials", "test_counts", 1664)):
        rows = read(HERE / (data + ".csv"))
        assert len(rows) == count
        unique = set()
        for r in rows:
            identity = (r["sample"], *key(r), r["rms"])
            assert identity not in unique
            unique.add(identity)
            assert int(r["lag"]) == LAGS[int(r["tile"]) % 4]
            r["pair"] = int(r["pair"])
            assert r["pair"] in (0, 1)
            for name in METHODS:
                on, off = float(r[name + "_on"]), float(r[name + "_off"])
                for label, cut in [(name, model["cut"][name])] + (
                        [(name + "_fixed", .1)] if name in ("fold", "inverse") else []):
                    r[label] = int(r[label])
                    assert r[label] == int(on >= cut > off)
            if r["sample"] == "training":
                training.add(r["star"])
            elif r["sample"] == "original":
                old = prior.pop(key(r))
                assert int(old["pair"]) == r["pair"]
                assert int(old["both"]) == r["pair"] * r["fold_fixed"]
                assert abs(float(old["min_target"]) - float(r["fold_on"])) < 1e-8
                assert abs(float(old["max_control"]) - float(r["fold_off"])) < 1e-8
            else:
                assert r["star"] not in training
        computed = [{k: str(v) for k, v in r.items()} for r in totals(rows)]
        assert computed == read(HERE / (summary + ".csv"))
    assert not prior and training == {"HIP118212", "HIP62207"}


def challenge_tables():
    groups = defaultdict(list)
    for r in read(HERE / "challenge_trials.csv"):
        assert int(r["challenge"]) == int(float(r["min_target"]) > 0 >= float(r["max_control"]))
        groups[(r["model"], r["rms"])].append(r)
    assert len(groups) == 11
    for row in read(HERE / "challenge_counts.csv"):
        data = groups.pop((row["model"], row["rms"]))
        assert len(data) == len(set(map(key, data))) == int(row["trials"]) == 192
        assert int(row["pair"]) == sum(int(r["pair"]) for r in data)
        for k in ("baseline", "challenge"):
            assert int(row[k+"_shape"]) == sum(int(r[k]) for r in data)
            assert int(row[k+"_both"]) == sum(int(r[k])*int(r["pair"]) for r in data)
    assert not groups


if __name__ == "__main__":
    primary = json.loads((HERE / "model.json").read_text())
    challenge = json.loads((HERE / "challenge_model.json").read_text())
    assert primary["hashes"] == digest() and challenge["hashes"] == hashes()
    assert challenge["classes"] == list(KINDS)
    assert np.linalg.eigvalsh(challenge["precision"]).min() > 0
    numerics()
    check_tables(primary)
    challenge_tables()
    print("Both fitted models, 128 original comparisons, controls and summaries verified.")
