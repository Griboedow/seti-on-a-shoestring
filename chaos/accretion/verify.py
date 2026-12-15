"""Verify receiver examples, discovery lock, saved choices and sensitivity offline."""
import hashlib
import json
import re
import sys

import numpy as np

from archive_rxte import BASE, HERE, NAMES, SCR
from inject import CASES, SEEDS, totals, waveform
from receiver import FIELDS, LIMIT, N, TAU, learn, prepare, validate, wrapped
from survey import check, data, read


def clocks():
    x = np.arange(3*N)
    phi = TAU*(x/16+.17)
    bands = np.stack((np.cos(phi), np.cos(phi+.72), np.cos(phi+.08*TAU)))
    measured = bands.reshape(3, 3, N).transpose(1, 0, 2).copy()
    measured[0, :, 100] = np.nan
    front = prepare(measured[0], 0)
    assert front["triples"] == N-5 and not {100, 101, 102}.intersection(front["end"])
    clean, model = learn(measured[0])
    assert abs(clean["period"]-16) < .02
    assert abs(wrapped(clean["lag"]-.08)) < .002 and clean["clock"]
    rng = np.random.default_rng(9521)
    signal, period, alphabet = waveform(0, 492, "gated")
    trials = signal+.03*rng.standard_normal(signal.shape)
    a, m = learn(trials[0])
    assert a["k"] == alphabet and abs(a["period"]/period-1) < .005
    assert a["joint"] and all(validate(trials[i], i, m)["joint"] for i in (1, 2))
    assert np.isclose(wrapped(.99), -.01)


def observations():
    meta = read("manifest.csv")
    assert [r["star"] for r in meta] == NAMES
    for r in meta:
        assert r["url"] == BASE+"xa_"+r["star"]+"_d1.col"
        assert all(re.fullmatch("[0-9a-f]{64}", r[k]) for k in ("sha256", "reduced"))
    assert sum(int(r["rows"]) for r in meta) == 3907245
    assert sum(int(r["size"]) for r in meta) == 609756480
    bank = json.loads((HERE / "tables.json").read_text())
    d = read("discovery.csv")+read("validation.csv")
    assert len(d) == len({(r["star"], r["epoch"]) for r in d}) == 54
    assert sum(int(r["days"]) for r in d) == 82534
    for star in NAMES:
        follow = [r for r in d if r["star"] == star]
        assert [r["epoch"] for r in follow] == list("ABC")
        model = bank[star]
        k = model["k"]
        counts = [k, k*k, 2, 2*k, 2*k*k]
        for key, n in zip(FIELDS, counts, strict=True):
            p = np.asarray(model["tables"][key])
            assert p.shape == (n, k) and (p > 0).all()
            np.testing.assert_allclose(p.sum(axis=1), 1)
        for row in follow:
            assert int(row["usable"]) and int(row["days"]) >= 900 and int(row["triples"]) >= 500
            assert int(row["k"]) == k and float(row["offset"]) == model["offset"]
            values = {key: float(val) for key, val in row.items() if key not in ("star", "epoch")}
            assert abs(values["period"]*model["frequency"]-1) < 1e-12
            power = min(values["ps"], values["ph"])
            assert values["powers"] == (power >= 15 and power > 3*values["window"])
            for key in ("soft", "lag"):
                delta = values[key]-model["reference"][key]
                assert np.isclose(values[key+"_error"], abs(delta-round(delta)))
            assert values["stable"] == (values["soft_error"] <= .125 and values["lag_error"] <= .08)
            assert values["clock"] == values["powers"]*values["stable"]
            gain = values["full"]-max(values[key] for key in FIELDS[:-1])
            assert np.isclose(values["gain"], gain)
            assert np.isclose(values["memory"], values["double"]-values["single"])
            assert values["path"] == (gain >= LIMIT) and values["joint"] == values["path"]*values["clock"]
        assert all(int(r["clock"]) for r in follow) == (star == "velax1")
    assert [sum(int(r["clock"]) for r in d if r["epoch"] == j) for j in "ABC"] == [6, 1, 2]
    assert not any(int(r["path"]) for r in d)
    assert max(d, key=lambda r: float(r["gain"]))["star"] == "cenx3"
    return d


def injections():
    rows = read("trials.csv")
    cells = {(s, seed, kind, a) for s in NAMES for seed in SEEDS for kind, a in CASES}
    for r in rows:
        cells.remove((r["star"], int(r["seed"]), r["model"], int(r["strength"])))
        assert int(r["correct"]) == (abs(float(r["estimate"])/float(r["period"])-1) <= .005
                                     and int(r["alphabet"]) == int(r["k"]))
        assert int(r["clock"]) == all(int(r[e+"_clock"]) for e in "ABC")
        assert int(r["path"]) == all(float(r[e+"_gain"]) >= LIMIT for e in "ABC")
        assert int(r["joint"]) == int(r["clock"])*int(r["path"])
        assert int(r["recovered"]) == int(r["joint"])*int(r["correct"])
    assert not cells
    summary = list(totals(rows))
    assert [{k: str(v) for k, v in r.items()} for r in summary] == read("recovery.csv")
    assert [r["recovered"] for r in summary] == [7, 62, 70, 0, 0, 0, 0]
    assert [r["clock"] for r in summary] == [61, 71, 72, 72, 72, 72, 72]


def replay(records):
    for (star, x), meta in zip(data(), read("manifest.csv"), strict=True):
        assert hashlib.sha256((SCR / meta["url"].split("/")[-1]).read_bytes()).hexdigest() == meta["sha256"]
        a, m = learn(x[0])
        run = [a]+[validate(x[i], i, m) for i in (1, 2)]
        for saved, new in zip((r for r in records if r["star"] == star), run, strict=True):
            for key, val in new.items():
                np.testing.assert_allclose(float(saved[key]), val, rtol=1e-8, atol=1e-11)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--cache"]):
        raise SystemExit("Use verify.py [--cache] without optimization")
    check()
    clocks()
    records = observations()
    injections()
    if sys.argv[1:]:
        replay(records)
    print("18 X-ray binaries, 54 epochs and 504 sensitivity trials verified.")
