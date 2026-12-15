"""Audit every exposure, test the absent slot, and check by explicit state evolution."""
import argparse
import csv
import json
import struct
import numpy as np
from archive import HERE, FILES, TIMES, FS, HEAD, SIZE, pin, load, read, measure, frequency, tune
from study import PLAN, CAL, FIRST, LAST, report, table
from decide import partial, schedule, score, frames, READERS
from retune import FINISH, evaluate, load_check


def epochs():
    for station, (_, origin, rows, size) in FILES.items():
        end = 0
        assert rows*SIZE <= size < (rows+1)*SIZE
        for stage, (t, duration) in TIMES.items():
            items = json.loads((HERE/f"{stage}_ranges.json").read_text())
            rec, = [r for r in items if r["station"] == station]
            assert rec["start"] >= end and rec["count"] == duration*SIZE
            end = rec["start"]+rec["count"]
            assert rec["start"] == (t-origin)*SIZE and end <= rows*SIZE
            assert rec["mode_and_uplink"] == ([[2, 255]] if station == 14 else [[3, 14]])
    assert sum(n for t, n in TIMES.values()) == 528


def dynamics():
    # Advance actual free oscillator states and verify cancellation of arbitrary
    # origin, linear slope, initial state and the constant coefficient c.
    rng = np.random.default_rng(12819)
    for name in READERS:
        gain = {"negative":-2, "passive":1, "double_budget":1, "four_reads":-1}[name]
        coeff = [1, -1, -1, 1] if gain == -1 else [2, -3, 0, 1]
        sign = rng.choice([-1, 1], size=257)
        c, p, a, slope = rng.uniform(-np.pi, np.pi, (4, len(sign)))
        for den in (32, 64, 128, 256, 512):
            d = sign*np.pi/den
            z = [p]
            for i in range(3):
                kick = d*(2 if name == "double_budget" else 1) if i == (0 if gain == 1 else 1) else 0
                z.append((gain*(z[-1]+kick)+c) % (2*np.pi))
            q = np.array(z).T+a[:, None]+slope[:, None]*np.arange(4)
            expected = d*READERS[name][0]*READERS[name][1]
            np.testing.assert_allclose(np.exp(1j*(q@coeff)), np.exp(1j*expected), atol=1e-12)


def blank(y):
    poisoned = y.copy()
    poisoned[:, :, 2] = complex(np.nan, np.nan)
    np.testing.assert_array_equal(y[:, :, [0, 1, 3]], poisoned[:, :, [0, 1, 3]])
    for before, after in zip(partial(y), partial(poisoned)):
        # Sum order can vary with memory layout of advanced-indexed arrays.
        np.testing.assert_allclose(before, after, rtol=1e-13, atol=1e-13)
    assert np.isfinite(y).all()


def independent(y, rows):
    # The measured R enters no classifier by itself. Compare simulated outcomes
    # via direct products of unit fields, avoiding the angle implementation.
    blank(y)
    assert np.all(y != 0)
    z = y/abs(y)
    a, b, c, d = z.transpose(2, 0, 1)
    g = a*a*b.conj()**3*d
    four = a*b.conj()*c.conj()*d
    np.testing.assert_allclose(g, np.exp(1j*partial(y)[0]), atol=2e-12)
    for row in rows:
        mode = row["reader"]
        den = row["divisor"]
        z0 = {"negative":g, "four_reads":four, "passive":g.conj(),
              "double_budget":g.conj()}[mode]
        delta = np.pi/den*(4 if mode in ("negative", "double_budget") else 2)
        mag = np.exp(1j*delta)
        pos = (z0*mag).imag > 0
        neg = (z0*mag.conjugate()).imag < 0
        arm = pos.sum(axis=1)+neg.sum(axis=1)
        both = pos.all(axis=0).sum()+neg.all(axis=0).sum()
        agree = (pos[0] == pos[1]).sum()+(neg[0] == neg[1]).sum()
        assert tuple(arm) == (row["correct14"], row["correct25"])
        assert (both, agree) == (row["joint"], row["agree"])
        assert row["trials"] == 2*len(pos[0])
        if "both_signs" in row:
            assert row["both_signs"] == (pos & neg).all(axis=0).sum()
        else:
            assert row["joint_per_scheduled_s"] == both/512
    for den in set(r["divisor"] for r in rows):
        pair = {r["reader"]:r for r in rows if r["divisor"] == den}
        if "double_budget" in pair:
            assert pair["double_budget"]["joint"] == pair["negative"]["joint"]


def raw_check(stage, ref):
    # Independently unpack one pair in every second and check a continuous
    # local mixer within the second. Poison raw offsets before any averaging.
    from archive import SCR, reduction
    x = read(stage)
    for k, station in enumerate(FILES):
        b = (SCR/f"{stage}_{station}.rsr").read_bytes()
        for j in range(len(x[k])):
            at = (173*j+7) % FS
            q, i = struct.unpack_from(">hh", b, j*SIZE+HEAD+4*at)
            assert x[k, j, at] == complex(2*i+1, 2*q+1)
    if stage == "pilot":
        measure(stage, online=False)
        return
    if stage == "check":
        from retune import reduce as follow
        data = load_check(raw=True)
        for width in (10, 250):
            for mode in ("fixed", "once", "refresh"):
                bad = x.copy()
                # Whole-seconds forfeited as pilots stay available for their
                # corresponding schedule. No missing sample from a test packet does.
                use = np.ones(256, bool)
                if mode == "once":
                    use[0] = False
                if mode == "refresh":
                    use[::16] = False
                mask = np.arange(FS)//width % 4 == 2
                bad[:, use] = np.where(mask, np.nan+1j*np.nan, x[:, use])
                poisoned = follow(bad, ref)[mode]
                for a, b in zip(partial(frames(data[mode], width, 10)), partial(frames(poisoned, width, 10))):
                    np.testing.assert_allclose(a, b, rtol=1e-13, atol=1e-13)
        return
    data = measure(stage, ref)
    for width in (5, 10, 25, 50, 125, 250):
        bad = x.copy()
        bad[:, :, np.arange(FS)//width % 4 == 2] = complex(np.nan, np.nan)
        poisoned = reduction(bad, ref)
        for key, base in [("fixed5", 5)]+([("guard10", 10)] if width == 10 else []):
            for a, b in zip(partial(frames(data[key], width, base)), partial(frames(poisoned[key], width, base))):
                np.testing.assert_allclose(a, b, rtol=1e-13, atol=1e-13)
    bad = x.copy()
    use = np.arange(128) % 16 != 0
    bad[:, use] = np.where(np.arange(FS)//10 % 4 == 2, np.nan+1j*np.nan, x[:, use])
    for a, b in zip(partial(frames(data["paid10"], 10, 10)), partial(frames(reduction(bad, ref)["paid10"], 10, 10))):
        np.testing.assert_allclose(a, b, rtol=1e-13, atol=1e-13)
    # Direct 10 ms rectangular projections, independent of stored 5 ms grouping.
    slow = x*np.exp(-2j*np.pi*ref[:, None, None]*np.arange(FS)/FS)
    np.testing.assert_allclose(slow.reshape(2, -1, 10).mean(axis=-1),
                               frames(data["fixed5"], 10, 5).reshape(2, -1), atol=.004)


def verify(raw=False):
    for name, keys in [("plan", PLAN), ("calibration", CAL), ("early_lock", FIRST),
                       ("late_lock", LAST), ("retune_lock", FINISH)]:
        pin(name+".json", keys)
    epochs()
    dynamics()
    pilot = tune(load("pilot")["initial"])
    assert pilot == json.loads((HERE/"tuning.json").read_text())
    for stage in ("early", "late"):
        data = load(stage)
        precision, trials, info = score(stage, data)
        summary = dict(**info, **report(stage, trials, pilot))
        summary["coverage"] = summary["acquisition"] and min(info["contrast"]) >= 4
        assert summary == json.loads((HERE/f"{stage}_summary.json").read_text())
        table(stage+"_trials.csv", trials)
        table(stage+"_precision.csv", precision)
        assert len(trials) == 200 and len(precision) == 10
        for mode, width, y in schedule(stage, data):
            independent(y, [r for r in trials if r["slot_ms"] == width and r["mode"] == mode])
    check = load_check()
    rows = evaluate(check)
    table("retune.csv", rows)
    assert len(rows) == 90
    for width in (10, 250):
        for mode in ("fixed", "once", "refresh", "match_once", "match_refresh"):
            if mode.startswith("match"):
                skip = np.arange(256) == 0 if mode.endswith("once") else np.arange(256) % 16 == 0
                x = check["fixed"][:, ~skip]
            else:
                x = check[mode]
            independent(frames(x, width, 10), [r for r in rows if r["slot_ms"] == width and r["mode"] == mode])
    assert np.array_equal(frequency(check["pilots"]), np.full((2, 16), 9))
    if raw:
        for stage in TIMES:
            raw_check(stage, np.array(pilot["frequency_hz"]))
    print("Both stations, 490 trial settings, clock budgets and missing-slot checks verified",
          "including 1,056 raw RSR rows" if raw else "offline")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    verify(parser.parse_args().raw)
