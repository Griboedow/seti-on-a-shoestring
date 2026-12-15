"""Recompute forecasts, tracking tests and randomized controls from pinned averages."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from survey import predictions, evaluate
from capture import (HERE, SCOUT, FIRST, FIELD, LINES, PLAN, LOCK, pin,
                     jobs, fetch, load, reduce, raw)
from detector import FREQ, DT, K, INDICES, peak, lag_stream
from challenge_motion import trial, totals, run, CASES
from simulate import develop
import stress


def compare(df, name):
    pd.testing.assert_frame_equal(df, pd.read_csv(HERE/name), check_dtype=False,
                                  check_exact=False, rtol=2e-6, atol=1e-8)


def ranges(full):
    spans = {}
    seen = 0
    for stage in FIRST:
        for field in FIELD:
            prefix = stage+"_"+field
            table = pd.read_csv(HERE/(prefix+"_ranges.csv"))
            assert len(table) == 64
            for job, rec in zip(jobs(stage, field), table.to_dict("records"), strict=True):
                r, k, ch = job
                lo, hi = raw.offsets(*job)
                assert [rec[j] for j in ("id", "block", "channel", "first", "last")] == [
                    int(r["id"]), k, ch, lo, hi]
                assert rec["packet"] == (k*16144 if ch == -1 else -1)
                assert len(rec["sha256"]) == 64 and 0 <= lo < hi < int(r["size"])
                spans.setdefault(int(r["id"]), []).append((lo, hi))
                seen += hi-lo+1
                if full:
                    assert fetch(job, offline=True) == rec
            if full:
                original = reduce(stage, field)
                for key, z in load(stage, field).items():
                    np.testing.assert_allclose(z, original[key], atol=2e-8, rtol=1e-6)
    assert len(spans) == 4 and seen == (516608+6400)*192
    for old in ("early", "check"):
        for r in pd.read_csv(SCOUT/(old+"_ranges.csv")).itertuples():
            if r.id in spans:
                spans[r.id].append((r.start, r.end))
    for iv in spans.values():
        iv.sort()
        assert all(i[1] < j[0] for i, j in zip(iv, iv[1:]))


def sky():
    table, rules = predictions(load("A", "W3"))
    compare(table, "selection.csv")
    assert json.loads((HERE/"forecast.json").read_text()) == rules
    for stage in FIRST:
        data = [load(stage, f) for f in FIELD]
        for samples in data:
            for z in samples.values():
                assert z.shape == (3, 2, 8072) and np.isfinite(z).all()
        frame, null = evaluate(stage, *data, rules)
        compare(frame, stage+"_scores.csv")
        assert frame.covered.all() and not frame.passed.any()
        if null is not None:
            compare(null, stage+"_null.csv")
            assert np.array_equal(null.maximum, null[list(LINES)].max(axis=1))
        # Direct Fourier sum checks both frequency doubling and group indexing.
        for r in frame.itertuples():
            assert r.index in INDICES and r.hz == FREQ[r.index]
            x = data[0][str(r.line)][0]
            c = lag_stream(x, r.delay, r.pol).mean(axis=1)
            c -= c.mean()
            coef = np.sum(c**2*np.exp(-4j*np.pi*r.hz*K*DT*np.arange(len(c))))
            np.testing.assert_allclose(r.score, abs(coef)/np.sum(abs(c)**2), atol=1e-11)


def synthetic(all_trials):
    df = pd.read_csv(HERE/"trials.csv")
    assert len(df) == 4*24*len(CASES) == 1152
    assert not df.duplicated(["name", "trial", "case", "amplitude"]).any()
    assert np.array_equal(df.recovered, df.tracked & df.duration & df.gate)
    assert (df.errors <= df.bits/2).all() and (df.tracked_errors <= df.known_bits/2).all()
    compare(totals(df), "sensitivity.csv")
    subset = df[(df.name == "W1667") & (df.trial == 27)]
    pd.testing.assert_frame_equal(pd.DataFrame(trial(("W1667", 27))), subset.reset_index(drop=True),
                                  check_exact=False, rtol=2e-6, atol=1e-8)
    if all_trials:
        compare(develop(), "development.csv")
        run()


if __name__ == "__main__":
    pin("plan.json", PLAN)
    pin("lock.json", LOCK)
    ranges("--raw" in sys.argv)
    sky()
    synthetic("--all-trials" in sys.argv)
    stress.check("--all-trials" in sys.argv)
    print("Drifting echoes: 384 disjoint ranges, 3 lines, 2 comparisons per forecast, "
          "398 maxima, 1,152 simulation records and 672 stress controls audited.")
