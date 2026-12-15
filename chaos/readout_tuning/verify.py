"""Recount all carrier decisions and performance summaries with independent arithmetic."""
import argparse
from decimal import Decimal
import hashlib
import io
import json
import math

import evaluate
import tuning as t


def load(name):
    return json.loads((t.HERE / name).read_bytes())


def close(left, right):
    assert math.isclose(left, right, rel_tol=2e-13, abs_tol=1e-15), (left, right)


def select(tables, ticks, maximize):
    """Derive extrema by summing exact decimal entries before division."""
    totals = {c: sum(Decimal(str(a[f])) for a in tables for f in (c-1, c, c+1)) for c in ticks}
    extreme = (max if maximize else min)(totals.values())
    return min(k for k, v in totals.items() if v == extreme)


def audit(cal, observed, report):
    assert cal["source_sha256"] == t.SHA and cal["first_tick"] == 547
    assert cal["powers_dBm"] == [-31, -28, -25, -22] and cal["frequency_unit_hz"] == 100000
    rows = {r: [dict(enumerate(x["ber"], x["first_tick"])) for x in group]
            for r, group in observed.items()}
    shared = set.intersection(*(set(a) for group in rows.values() for a in group))
    assert shared == set(range(547, 574))
    common = range(min(shared)+1, max(shared))
    assert list(common) == list(evaluate.COMMON)
    forecast = True
    for r, alternate in (("0.5", "1"), ("1", "0.5")):
        info, other = cal["data"][r], cal["data"][alternate]
        eps = [dict(enumerate(a, 547)) for a in info["epsilon_dB"]]
        length = [dict(enumerate(a, 547)) for a in info["length_mV"]]
        assert len(eps) == len(length) == len(rows[r]) == 4
        assert all(len(a) == 29 for a in eps+length)
        for choices in (range(548, 575), common):
            assert info["fixed"] == select(eps, choices, True)
            assert info["adaptive"] == [select([a], choices, True) for a in eps]
            assert info["amplitude"] == [select([a], choices, True) for a in length]
            assert info["weak_fixed"] == info["adaptive"][0]
        chosen = dict(fixed=[info["fixed"]]*4, adaptive=info["adaptive"], amplitude=info["amplitude"],
                      weak_fixed=[info["weak_fixed"]]*4, transfer_fixed=[other["fixed"]]*4,
                      transfer_adaptive=other["adaptive"],
                      hindsight_fixed=[select(rows[r], common, False)]*4,
                      hindsight_adaptive=[select([a], common, False) for a in rows[r]],
                      hindsight_full=[select([a], range(min(a)+1, max(a)), False) for a in rows[r]])
        policies = report[r]["policies"]
        assert set(policies) == set(chosen)
        for key, ticks in chosen.items():
            saved = policies[key]
            assert ticks == saved["ticks"]
            for i, c in enumerate(ticks):
                samples = [rows[r][i][c+j] for j in (-1, 0, 1)]
                assert 0 <= min(samples) <= max(samples) <= 1
                close(saved["ber"][i], sum(samples)/3)
                close(saved["center"][i], samples[1])
                close(saved["worst"][i], max(samples))
        for method, rec in report[r]["comparisons"].items():
            prefix = "transfer_" if method == "other_rate" else ""
            column = "ber" if prefix else method
            a, f = [policies[prefix+k][column] for k in ("adaptive", "fixed")]
            for values, name in ((a, "adaptive"), (f, "fixed")):
                close(rec["high_"+name], sum(values[2:])/2)
                close(rec["mean_"+name], sum(values)/4)
            signs = [(x > y)-(x < y) for x, y in zip(a, f)]
            assert [rec[k] for k in ("better", "equal", "worse")] == [signs.count(i) for i in (-1, 0, 1)]
            high_pass = sum(f[2:]) > 0 and 4*sum(a[2:]) <= 3*sum(f[2:])
            all_pass = 10*sum(a) <= 11*sum(f)
            assert (high_pass, all_pass) == (rec["high_pass"], rec["all_pass"])
            if method == "ber":
                forecast &= high_pass and all_pass
    assert report["passed"] == forecast


def raw(fetch, cal, observed):
    import numpy as np

    with t.archive(fetch) as src:
        assert hashlib.md5(t.ZIP.read_bytes()).hexdigest() == "4ce757e160662883b90d231b52bb6788"
        assert t.tune(src) == cal and evaluate.observations(src) == observed
        for r in t.RATES:
            for i, level in enumerate(t.POWERS):
                # Read the columns independently and check the archive labels.
                for response in (True, False):
                    member = t.path(r, level, response)
                    explanation = [s for s in src.namelist() if s.endswith("explanation.txt")
                                   and s.rsplit("/", 1)[0] == member.rsplit("/", 1)[0]]
                    assert len(explanation) == 1
                    labels = src.read(explanation[0]).decode().lower()
                    assert "drive frequency (hz)" in labels
                    a = np.loadtxt(io.BytesIO(src.read(member)))
                    np.testing.assert_array_equal(np.diff(a[:, 0]), 100000.)
                    if response:
                        assert "measured epsilon" in labels and "measured l" in labels
                        subset = a[(a[:, 0] >= 54700000) & (a[:, 0] <= 57500000)]
                        for k, col in (("epsilon_dB", 1), ("length_mV", 3)):
                            np.testing.assert_array_equal(subset[:, col], cal["data"][r][k][i])
                    else:
                        assert "measured bit error ratio" in labels
                        a = a[2:]
                        missing = a[~np.isfinite(a[:, 1]), 0].tolist()
                        assert missing == ([57400000., 57500000.] if (r, level) == ("1", -31) else [])
                        a = a[np.isfinite(a[:, 1])]
                        assert a[0, 0]/100000 == observed[r][i]["first_tick"]
                        np.testing.assert_array_equal(a[:, 1], observed[r][i]["ber"])


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true", help="Read cached data archive.")
    parser.add_argument("--fetch", action="store_true", help="Download archive if missing, then verify.")
    args = parser.parse_args()
    for lock in ("plan.json", "design.json", "forecast.json", "coverage_lock.json", "result_lock.json"):
        t.hashes(lock)
    cal, observed, result = [load(k+".json") for k in ("calibration", "measurements", "results")]
    audit(cal, observed, result)
    assert evaluate.complete_scores(cal, observed) == result
    print("Verified both rates, four drive levels, chosen frequencies and nine policies.")
    if args.raw or args.fetch:
        raw(args.fetch, cal, observed)
        print("Verified the source ZIP and independently parsed all 16 experimental series.")


if __name__ == "__main__":
    main()
