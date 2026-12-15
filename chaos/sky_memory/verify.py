"""Offline replay of matching, calibration, branch counts and controls."""
import argparse
import json

import numpy as np
import pandas as pd

import daily
import match
import monitor as mon
import reader


def verify_model(new, old):
    if isinstance(old, dict):
        assert old.keys() == new.keys()
        for key in old:
            verify_model(new[key], old[key])
    elif isinstance(old, str):
        assert new == old
    else:
        np.testing.assert_allclose(new, old, rtol=1e-9, atol=1e-11)


def check_match(d):
    prefix = reader.PREFIX[d]
    data = pd.read_csv(mon.HERE / (prefix+"bins.csv"))
    select = match.selection if d == 3 else daily.select
    pairs, info = select(data[["mjd", "B", "B_err"]])
    mon.save(prefix+"pairs.csv", pairs)
    mon.save(prefix+"coverage.csv", info)
    assert len(set(pairs.early) | set(pairs.late)) == 2*len(pairs)
    assert (pairs.early < pairs.late).all() and (pairs.factor <= 1.10).all()
    assert (pairs.early_B > 0).all() and (pairs.late_B > 0).all()
    test = {year: len(pairs[pairs.year==year]) for year in [2007, 2010]}
    assert test == ({2007: 8, 2010: 2} if d == 3 else {2007: 18, 2010: 8})
    assert not set(reader.CONTROLS) & set(pairs.year)
    assert not (set(reader.TRAIN["C"]) & set(reader.TEST["C"]))
    assert not (set(reader.TRAIN["BAT"]) & set(reader.TEST["BAT"]))


def check_counts(rows, table, models):
    for (days, inst, event), group in rows.groupby(["days", "instrument", "year"]):
        model = models[f"{days}_{inst}"]
        rule = model["thresholds"]["ratio"]
        assert model["linear"]["lag"]["feature"] == "lag24"
        assert model["linear"]["lag"]["beta"][2] < 0
        pred = group.H > rule["cutoff"] * group.B
        assert np.array_equal(pred, group.ratio_vote)
        early = group[group.early == 1].set_index("pair")
        late = group[group.early == 0].set_index("pair")
        assert (early.H > late.H).all() and (early.ratio > late.ratio).all()
        result = table[(table.days == days) & (table.instrument == inst) &
                       (table.year == event) & (table.scope == "all")].iloc[0]
        n = len(early)
        assert n == result.pairs == len(late)
        for key in ["ratio", "brightness", "date", "lag", "instant", "drift", "residual"]:
            a = early[key+"_vote"].sum()
            b = n - late[key+"_vote"].sum()
            assert np.isclose((a+b)/(2*n), result[key])
        assert result.lag >= result.ratio
    bat = rows[(rows.days == 1) & (rows.instrument == "BAT")]
    assert len(bat) == 16 and (bat.H <= 0).sum() == 6


def verify(raw=False, fetch=False):
    for name in ["acquisition.json", "daily_lock.json", "training_lock.json", "result_lock.json"]:
        for filename, sha in json.loads((mon.HERE / name).read_text()).items():
            assert mon.hash_file(filename) == sha, filename
    # Greedy nearest-neighbor can lose a pair here. Cardinality comes first.
    assert match.pair(np.array([1., 1.09]), np.array([.92, 1.02])) == [(0, 0), (1, 1)]
    assert match.pair(np.array([1.]), np.array([1.11])) == []
    if raw or fetch:
        mon.reduce(fetch)
        mon.save("daily_bins.csv", daily.daily_bins())
        print("Checked ASM file and Swift/BAT numeric history against both bin tables.")
    for d in (1, 3):
        check_match(d)
    frozen = json.loads((mon.HERE / "models.json").read_text())
    verify_model(reader.train(), frozen)
    results = reader.decisions(frozen)
    summary = reader.scores(results)
    mon.save("decisions.csv", results)
    mon.save("scores.csv", summary)
    check_counts(results, summary, frozen)
    print("Verified both matchings, four fits, branch decisions, lag controls and diagnostics.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--raw", action="store_true", help="also read cached files without internet")
    mode.add_argument("--fetch", action="store_true", help="download missing raw data before replay")
    args = p.parse_args()
    verify(args.raw, args.fetch)
