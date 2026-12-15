"""Audit byte ranges, independent path checks, all forecasts and calibrated examples."""
from pathlib import Path
import sys

# Spawned Windows workers inherit paths to the older maser search as well.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from search import read, analyze, combine, null
from data import (HERE, MASERS, PLAN, FROZEN, OBS, TARGETS, FIT, TEST, BLOCKS, LENGTH,
                  build, pin, jobs, download, np, pd, json)
from receiver import measure, series, axis, randomized, scan
from challenge import CASES, TRIALS, totals, trial, run
from limits import aperture, drift, WAVELENGTH, T


def compare(df, name):
    pd.testing.assert_frame_equal(df, pd.read_csv(HERE/name), check_exact=False,
                                  rtol=2e-6, atol=1e-8, check_dtype=False)


def provenance(raw):
    intervals = {}
    total = 0
    for stage in OBS:
        table = pd.read_csv(HERE/(stage+"_ranges.csv"))
        expected = list(jobs(stage))
        assert len(expected) == len(table)
        for job, actual in zip(expected, table.to_dict("records"), strict=True):
            assert all(actual[k] == val for k, val in job.items())
            assert len(actual["sha256"]) == 64 and actual["block"] not in range(2, 8)
            start, end = actual["first"], actual["last"]
            assert 0 <= start < end < 17180721152
            intervals.setdefault(actual["file_id"], []).append((start, end))
            total += end-start+1
            if job["channel"] == -1:
                extra = 1280 if stage == "far" and job["field"] == "S269" else 0
                assert actual["packet"] == (actual["block"]+extra)*16384
            if raw:
                assert download(job, offline=True) == actual
    assert total == 336609280 and len(intervals) == 7
    # Compare against both ancestral surveys by actual catalogue file id.
    for folder in (MASERS, MASERS/"fields"):
        for stage in (["A", "B"] if folder == MASERS else ["A", "B", "OFF"]):
            table = pd.read_csv(folder/(stage+"_ranges.csv"))
            for r in table.to_dict("records"):
                fid = r.get("file_id", r.get("id"))
                if fid in intervals:
                    intervals[fid].append((r["start"], r["end"]))
    for iv in intervals.values():
        iv.sort()
        assert all(i[1] < j[0] for i, j in zip(iv, iv[1:]))
    if raw:
        for stage in OBS:
            data, df = build(stage)
            compare(df, stage+"_lines.csv")
            loaded = read(stage)
            for k, x in data.items():
                np.testing.assert_allclose(x, loaded[k], rtol=1e-6, atol=2e-5)


def algorithm():
    rng = np.random.default_rng(132)
    x = rng.normal(size=(2, BLOCKS, LENGTH))+1j*rng.normal(size=(2, BLOCKS, LENGTH))
    for d, w, p in ((4, 16, 0), (32, 16, 2), (25, 32, 1), (12, 64, 2)):
        a = measure(x, (d, w, p))
        direct = [axis(series(x, d, w, p, k))["R"] for k in range(0, w, w//8)]
        assert a["origin"] == int(np.argmax(direct))*w//8
        np.testing.assert_allclose(max(direct), a["R"], rtol=1e-10)
    r = randomized(x, 2, rng)
    z = np.fft.fft(r)
    old = np.fft.fft(x)
    for u in z:
        np.testing.assert_allclose(u[0]*u[1].conj(), old[0]*old[1].conj(), atol=1e-10)
        np.testing.assert_allclose(abs(u), abs(old), atol=1e-10)
    # A perfect balanced line of complex products has no mean correlation.
    u = np.tile([1, 1, -1, -1], (16, 4))*np.exp(.71j)
    assert axis(u)["mean_abs"] < 1e-10 and axis(u)["R"] > .999999
    expected = scan(x[None])[1][0]
    for phase in (.42, -.85):
        np.testing.assert_allclose(scan(x[None]*np.exp(1j*phase))[1][0], expected, atol=1e-12)


def observational():
    rules = json.loads((HERE/"forecast.json").read_text())
    scores = {}
    for stage in OBS:
        data = read(stage)
        df, selected = analyze(data, None if stage == FIT else rules)
        assert selected == {k: rules[k] for k in data}
        for z in data.values():
            assert z.shape == (3, 2, BLOCKS, LENGTH) and np.isfinite(z).all()
        if stage in TEST:
            refs = null(data, rules, stage)
            compare(refs, stage+"_null.csv")
            df["exceed"] = [(refs.maximum >= s).sum() for s in df.R]
            df["tail"] = (1+df.exceed)/200
        compare(df, stage+"_scores.csv")
        scores[stage] = df
    results = combine(scores)
    compare(results, "results.csv")
    assert results.covered.all() and not results.passed.any()
    assert list(scores[FIT].query("local_pass").name) == ["W1667"]
    assert all(not scores[s].local_pass.any() for s in TEST)


def sensitivity():
    df = pd.read_csv(HERE/"trials.csv")
    assert len(df) == len(TARGETS)*TRIALS*len(CASES) == 1440
    assert not df.duplicated(["name", "trial", "case", "amplitude"]).any()
    assert np.array_equal(df.exact, (df.lag == df.fit_lag) & (df.width == df.fit_width))
    assert np.array_equal(df.recovered, df.exact & df.passed)
    assert (df.errors <= df.bits/2).all()
    compare(totals(df, ["case", "amplitude"]), "sensitivity.csv")
    compare(totals(df, ["name", "case", "amplitude"]), "line_sensitivity.csv")
    d = df[(df.case == "chaos") & (df.amplitude == .40)]
    assert (d.lag == d.fit_lag).sum() == 95 and d.passed.sum() == 61
    assert d.recovered.sum() == 40 and d.bits.sum() == 11376 and d.errors.sum() == 234
    replay = pd.DataFrame(trial(("W1665", 4)))
    saved = df[(df.name == "W1665") & (df.trial == 4)].reset_index(drop=True)
    pd.testing.assert_frame_equal(replay, saved, check_exact=False, atol=1e-7)
    if "--all-trials" in sys.argv:
        run()
    compare(aperture(), "aperture.csv")
    compare(drift(), "drift.csv")
    assert np.isclose(np.sinc(2*T*drift().iloc[0].differential_hz), .90)
    assert np.isclose(drift().iloc[-1].path_change_m, WAVELENGTH/2)


if __name__ == "__main__":
    pin("plan.json", PLAN)
    pin("lock.json", FROZEN)
    provenance("--raw" in sys.argv)
    algorithm()
    observational()
    sensitivity()
    print("Signed echoes: 320 disjoint ranges, 4 line forecasts, 398 validation maxima, "
          "1,440 sensitivity records and physical scales checked.")
