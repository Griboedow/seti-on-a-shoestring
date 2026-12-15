"""Offline audit of acquisition, predictions, gate counts and injection labels."""
from collections import Counter
import json
import numpy as np

from inputs import HERE, NEW, collect, read, schedule
from receiver import combine, discover, errors, gate, later
from search import locked
from simulate import CASES, parameters, signal, totals


def check_scores():
    rows = schedule()
    new = read(HERE/"manifest.csv")
    assert len(new) == len({r["sha256"] for r in new}) == 112
    for old, r in zip([r for r in rows if r["scan"] >= 2], new, strict=True):
        assert r["key"] == old["key"] and r["md5"] == old["md5"]
        assert tuple(map(int, r["blocks"].split())) == NEW
        assert float(r["dt"]) == collect.DT and r["sha256"] != old["original"]
    assert [r["key"] for r in rows] == [r["key"] for r in read(HERE/"reductions.csv")]
    first, later_rows = [read(HERE/f) for f in ("forecast.csv", "visits.csv")]
    models = json.loads((HERE/"models.json").read_text())
    final = read(HERE/"validation.csv")
    assert len(first) == len(models) == len(final) == 28*32 and len(later_rows) == 2*len(first)
    strong = 0
    for i, out in enumerate(final):
        g, t = divmod(i, 32)
        model = models[f"{g}_{t}"]
        checks = []
        raw = []
        for j, r in enumerate([first[i], *later_rows[2*i:2*i+2]]):
            assert (int(r["group"]), int(r["tile"]), int(r["scan"])) == (g, t, j*2)
            assert rows[g*6]["star"] == out["star"] == r["star"]
            assert (out["group"], out["tile"]) == (r["group"], r["tile"])
            if not j:
                assert bool(model) == bool(int(r["usable"]))
            if not int(r["usable"]):
                checks.append(None)
                continue
            x = {k: float(r[k]) for k in ("period", "power", "off", "gain", "backward", "error", "balance")}
            assert np.isfinite(list(x.values())).all()
            assert 5 <= model["width"] <= 9 and model["bit"] in (0, 1)
            assert len(model["beta"]) == 3 and len(model["table"]) == 12
            if not j:
                assert model["period"] == x["period"]
            decision = gate(x, model["period"])
            assert all(int(r[k]) == v for k, v in decision.items())
            raw.append(x["power"] >= 8 and abs(x["period"]/model["period"]-1) <= .003)
            checks.append(decision)
        assert all(int(out[k]) == v for k, v in combine(checks).items())
        strong += len(raw) == 3 and all(raw)
    usable = [r for r in final if int(r["usable"])]
    assert len(usable) == 756 and len({r["star"] for r in usable}) == 20
    assert len({r["group"] for r in usable}) == 28 and strong == 20
    assert all(int(r[k]) == 0 for r in final for k in ("clock", "law", "code", "joint"))
    assert [sum(int(r[k] or 0) for r in first) for k in ("usable", "clock", "law", "code")] == [824, 21, 0, 2]
    frame = []
    for tile in range(3):
        data = [r for r in later_rows if int(r["usable"]) and int(r["tile"]) == tile]
        match = [r for r in data if float(r["power"]) >= 8 and
                 abs(float(r["period"])*1000*collect.DT/(120/26)-1) <= .001]
        frame.append((len(data), len(match), sum(float(r["off"]) >= 8 for r in match)))
        if tile == 1:
            assert len({r["star"] for r in match}) == 18
            median = np.median([float(r["period"])*1000*collect.DT for r in match])
            assert round(float(median), 5) == 4.61532
    assert frame == [(55, 0, 0), (53, 33, 33), (54, 17, 11)]
    print("Fully usable", len(usable), "clock before comparison", strong, "shared-frame counts", frame)


def check_trials():
    rows = read(HERE/"trials.csv")
    expected = {(g, (7*g+8*j)%32, kind, a) for g in range(28) for j in range(4) for kind, a in CASES}
    for r in rows:
        g, tile = int(r["group"]), int(r["tile"])
        expected.remove((g, tile, r["model"], int(r["rms"])))
        p, w, bit, _ = parameters(g, tile)
        assert (float(r["period"]), int(r["width"]), int(r["bit"])) == (p, w, bit)
        assert int(r["joint"]) == min(int(r[k]) for k in ("usable", "clock", "law", "code"))
        assert int(r["recovered"]) == min(int(r[k]) for k in ("joint", "location", "rule"))
    assert not expected
    summary = list(totals(rows))
    assert [{k: str(v) for k, v in r.items()} for r in summary] == read(HERE/"recovery.csv")
    assert [r["joint"] for r in summary] == [1, 59, 90, 0, 0, 0, 0, 0]
    assert all(r["usable"] == 91 for r in summary)
    print("Placement checks", len(rows), "simulated joint passes", [r["joint"] for r in summary])


def check_receiver():
    rng = np.random.default_rng(34987)
    for w in range(5, 10):
        x = rng.normal(size=197)
        for bit in (0, 1):
            naive = []
            for j in range(w):
                bits = (x[j:j+((len(x)-j)//w)*w] > 0).reshape(-1, w)
                naive.append((np.logical_xor.reduce(bits, axis=1) != bit).mean())
            assert errors([x], w, bit) == min(naive)
    stats = []
    truth = (9.74, 7, 1, .49)
    for i in range(3):
        on = np.stack([signal(truth, [295, i, j], "coded") for j in range(4)])
        off = rng.normal(size=on.shape)
        if not i:
            model, row = discover((on, off))
            assert (model["width"], model["bit"]) == truth[1:3]
        else:
            row = later((on, off), model)
        assert abs(row["period"]/truth[0]-1) < .001
        stats.append(row)
    assert combine(stats)["joint"]
    print("Independent parity alignment and noiseless receiver example passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    locked()
    check_receiver()
    check_scores()
    check_trials()
