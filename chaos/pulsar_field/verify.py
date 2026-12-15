"""Check local locks, non-overlap, phase forecasts and synthetic controls."""
from second import (HERE, NEW, FROZEN, FILES, lock, np, pd, json, longitude,
                    COARSE, T, load, select, records)
from field import KEYS, predict, NU
from acquire import jobs, digest, SCR, SIZE
from confirm import extra
import sys


def receipts():
    pilot_lon = json.loads((HERE/"pilot.json").read_text())["longitude"]
    ranges = []
    for name in ["pilot", "check", *"ABCDEF"]:
        sample = list(extra()) if name == "check" else jobs(name, longitude() if name in NEW else pilot_lon)
        df = pd.read_csv(HERE/(name+"_ranges.csv"))
        assert len(sample) == len(df)
        for (key, start, n), r in zip(sample, df.itertuples()):
            assert key == r.name and len(r.sha256) == 64
            assert r.first == 2*start and r.last == 2*(start+n)-1
            if "--raw" in sys.argv:
                assert digest((SCR/(key+".bin")).read_bytes()) == r.sha256
            ranges.append((r.first, r.last))
    ranges.sort()
    assert len(ranges) == 464 and ranges[0][0] == 0 and ranges[-1][1] < SIZE
    assert all(a[1] < b[0] for a, b in zip(ranges, ranges[1:]))
    assert sum(hi-lo+1 for lo, hi in ranges) == 2527145356


def verify():
    lock("pilot", FILES)
    lock("A", KEYS)
    lock("D", FROZEN)
    receipts()
    ctrl = pd.read_csv(HERE/"gate_check.csv")
    assert (abs(ctrl.loc[ctrl.band == "aligned", "displacement_ms"]) > 6.5536).all()
    assert (abs(ctrl.loc[ctrl.band != "reverse", "displacement_ms"]+15.9232) < 1.1).all()
    assert np.isclose(longitude(), .28256641783)
    for stage in "ABCDEF":
        rule = json.loads((HERE/("second_forecast.json" if stage in NEW else "forecast.json")).read_text())
        coeff = pd.read_csv(HERE/(stage+"_coeff.csv"))
        table = pd.read_csv(HERE/(stage+"_phase.csv"))
        assert len(coeff) == 32 and list(table.track) == ["primary", "strongest"]
        for r in table.itertuples():
            info = rule[r.track]
            b = info["bin"]
            assert COARSE[b//T] == info["coarse"] and b % T == info["fine"]
            assert abs(438+20*NU.ravel()[b]-info["mhz"]) < 1e-9
            def values(gate):
                prefix = r.track+"_"+gate+"_"
                return (coeff[prefix+"i"]+1j*coeff[prefix+"q"]).to_numpy()
            y = np.array([values("on"), values("off")])
            for k, v in predict(y, info["angle"]).items():
                np.testing.assert_allclose(v, getattr(r, k), atol=1e-8)
            assert not r.passed
        if "--raw" in sys.argv:
            lon = longitude() if stage in NEW else json.loads((HERE/"pilot.json").read_text())["longitude"]
            x = load(stage, lon)
            if stage in "AD":
                rerun = select(x)
                for k in ("primary", "strongest"):
                    assert rerun[k]["bin"] == rule[k]["bin"]
                assert rerun["n"] == rule["n"]
            for name, df in records(x, rule).items():
                if name == "spin" and stage not in NEW:
                    continue
                stored = pd.read_csv(HERE/(stage+"_"+name+".csv"))
                pd.testing.assert_frame_equal(df, stored, check_exact=False, atol=1e-6, rtol=1e-6)
    d = pd.concat([pd.read_csv(HERE/(v+"_spin.csv")).assign(stage=v) for v in NEW])
    assert len(d) == 96 and (d.all_robust > 0).sum() == 78
    assert (d.groupby("stage")[["low_robust", "high_robust", "all_robust"]].mean() > 0).all().all()
    np.testing.assert_allclose(d.all_robust.mean(), .006036213409)
    tests = pd.read_csv(HERE/"sensitivity.csv")
    assert list(tests.recovered) == [0, 1, 60, 60, 0, 0, 0] and (tests.trials == 64).all()
    if "--raw" in sys.argv:
        from inject import instantiate, experiment
        pd.testing.assert_frame_equal(experiment(*instantiate()), tests)
    print("B1642-03: 464 disjoint ranges, 78/96 positive power differences, no phase transfer.")


if __name__ == "__main__":
    verify()
