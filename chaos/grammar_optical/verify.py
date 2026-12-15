"""Reconcile the archived visits, controls and synthetic trials without the FITS files."""
import subprocess
import sys
import numpy as np
import pandas as pd

from spectrum import INPUTS, TESTS, concentration
from payload import FILES as PAYLOAD, decode, summarize
from ablation import INPUTS as ABLATION, check as check_arms
from retest import alphabet
from followup import FILES as FOLLOWUP, WASP
from checkpoint import FILES as CHECKPOINT
from beta import TIC, OFFSETS
from model import HERE, TRACKS, MIN, TOL
from records import panel, lock, bank
from run_search import inputs
from weak import EXTRA, LIMIT
import periods

EXPECT = {("old", "memory"): (679, [65, 30], 26), ("old", "frame"): (675, [36, 0], 0),
          ("nearby", "memory"): (170, [6, 2, 2], 1), ("nearby", "frame"): (171, [3, 0, 0], 0),
          ("nearby_weak", "weak"): (168, [2, 0, 1], 0)}


def read(name):
    return pd.read_csv(HERE/(name+".csv"))


def margins(d):
    assert d.status.eq("usable").all() and d.chunks.ge(8).all()
    np.testing.assert_allclose(d.margin, np.minimum(d.pdc, d.sap)-np.maximum(0, d.sky),
                               atol=2e-11, rtol=0)


def comparisons(d):
    assert d.local_ge.between(0, 199).all() and d.fourier_ge.between(0, 99).all()
    assert d.clear.equals(d.local_ge.eq(0) & d.fourier_ge.eq(0))
    assert d.spectral_error.ge(0).all()
    for family in ("local", "fourier"):
        assert d[family+"_ge"].eq(0).equals(d[family+"_max"] < d.pdc-1e-12)


def survey(group, stages):
    weak = group.endswith("weak")
    name = "nearby" if weak else group
    fits = bank(group)
    rows = {s: read(group+"_"+s) for s in stages}
    for stage, d in rows.items():
        r = panel(name, stage)
        exposure = [(x["TICID"], x["sector"]) for x in r]
        assert list(zip(d.TICID, d.sector)) == (exposure if weak else [z for z in exposure for _ in TRACKS])
        if not weak:
            assert d.track.tolist() == list(TRACKS)*len(r)
        if stage != "A":
            assert (d.sector > rows["A"].sector).all()
        ready = d.status.eq("usable")
        margins(d[ready])
        assert not d.loc[~ready, "passed"].any()
        expected = d.margin.ge(MIN)
        if stage != "A":
            agrees = (d.period/rows["A"].period-1).abs() <= TOL
            assert np.array_equal(d.loc[ready, "agrees"], agrees[ready])
            expected &= agrees
        if weak:
            expected &= d["info"].le(LIMIT)
            if stage != "A":
                m = expected & rows["A"].passed
                assert not d.loc[~m, "clear"].any()
                if m.any():
                    comparisons(d[m])
        assert expected.equals(d.passed)
    a = rows["A"]
    assert {int(t) for t in fits} == set(a.TICID)
    if weak:
        assert (a.status == "strong_pairs").sum() == 2 and (a.status == "coverage").sum() == 10
    for r in a.itertuples():
        f = fits[str(r.TICID)]
        if not weak:
            f = f.get(r.track)
        assert (f is not None) == (r.status == "usable")
        if f is None:
            continue
        assert (f["k"], f["d"], f["mode"]) == (r.k, r.d, r.mode)
        assert abs(f["margin"]-r.margin) < 1e-10
        assert len(f["table"]) == f["k"]**(f["d"]+1)
        p = np.exp2(f["table"]).reshape(-1, f["k"])
        assert (p > 0).all()
        np.testing.assert_allclose(p.sum(axis=1), 1., atol=1e-12, rtol=0)
    all_ok = np.logical_and.reduce([d.status.eq("usable") for d in rows.values()])
    all_pass = np.logical_and.reduce([d.passed for d in rows.values()])
    for track in (["weak"] if weak else TRACKS):
        m = np.ones(len(a), dtype=bool) if weak else a.track.eq(track)
        actual = ((m & all_ok).sum(), [d.passed[m].sum() for d in rows.values()], (m & all_pass).sum())
        assert actual == EXPECT[group, track], (group, track, actual)
    if not weak:
        crossing = a.passed.copy()
        for stage in stages[1:]:
            b = rows[stage]
            crossing &= b.passed
            checks = read(f"{name}_{stage}_controls")
            assert checks.stage.eq(stage).all()
            assert list(zip(checks.TICID, checks.track)) == list(zip(a.TICID[crossing], a.track[crossing]))
            assert list(checks.sector) == list(b.sector[crossing])
            np.testing.assert_allclose(checks.pdc, b.pdc[crossing], atol=1e-11)
            comparisons(checks)
            assert checks.clear.sum() == (17 if group == "old" else 1)
            if name == "nearby":
                assert checks.TICID.tolist() == [TIC]
    return set(a.TICID)


def stellar():
    b = read("beta")
    modes = read("additional_modes")
    draws = read("beta_synthetic")
    assert len(b) == 15 and len(modes) == 12 and len(draws) == 297
    for stage, sector in zip("ABC", [4, 34, 87], strict=True):
        f = b[b.stage.eq(stage)].set_index("offset")
        assert list(f.index) == OFFSETS and f.sector.eq(sector).all()
        assert f.measured.nunique() == 1 and f.r2_pdc.between(0, 1).all()
        s = f.loc[0.]
        assert s.r2_pdc > .5 and s.fit >= MIN and s.residual < f.drop(0).residual.min()
        assert MIN < s.residual < s.measured
        m = modes[modes.stage.eq(stage)].set_index("removed")
        assert m.sector.eq(sector).all()
        np.testing.assert_allclose(m.loc[["observed", "12"], "margin"], [s.measured, s.residual])
        assert m.at["54", "margin"] < 0 and m.at["54", "r2"] > s.r2_pdc
        assert m.at["slow", "margin"] > s.residual
        x = draws[draws.stage.eq(stage)]
        assert list(x.draw) == list(range(99)) and x.passed.all() and x.margin.ge(MIN).all()
        assert x.sector.eq(sector).all()
        if stage != "A":
            raw = read("nearby_"+stage)
            observed = raw[raw.TICID.eq(TIC) & raw.track.eq("memory")].iloc[0]
            assert abs(observed.margin-s.measured) < 1e-10
    trace = read("beta_trace")
    assert len(trace) == 121 and trace.hour.is_monotonic_increasing and trace.hour.between(0, 4).all()
    assert trace.observed.corr(trace.fit) > .85
    assert (HERE/"starlight.png").read_bytes()[:8] == bytes.fromhex("89504e470d0a1a0a")
    w = read("wasp")
    margins(w)
    assert sorted(w.sector.unique()) == [2, 3, 29, 30, 69, 96]
    assert len(w) == 66 and not w.duplicated(["sector", "mask"]).any()
    assert w.retained.equals(w.clear & w.concentration.le(.45))
    full = w[w["mask"].eq("full")]
    assert full.retained.sum() == 5 and full.margin.ge(MIN).all()
    assert w[w["mask"].eq("primary")].margin.lt(0).sum() == 6
    assert w[w["mask"].str.startswith("shift")].groupby("sector").margin.apply(
        lambda x: (x >= MIN).sum()).eq(7).all()


def challenges():
    seen = set()
    for name, n, cases, tracks in [("injections", 24, 12, 2), ("retest", 32, 14, 3)]:
        d = read(name)
        assert len(d) == n*cases*tracks and d.TICID.nunique() == n
        assert not d.duplicated(["TICID", "waveform", "ppm", "track"]).any()
        assert d.groupby(["waveform", "ppm", "track"]).size().eq(n).all()
        assert seen.isdisjoint(d.TICID)
        seen.update(d.TICID)
        assert d.passed.equals(d.crossed & d.local_ge.eq(0) & d.fourier_ge.eq(0))
        assert d.loc[d.crossed, ["margin_a", "margin_b"]].ge(MIN).all().all()
        eligible = d.passed & d["mode"].eq(0) & d.d.eq(2)
        eligible &= (d.duration_a/d.true_a-1).abs().le(TOL) & (d.duration_b/d.true_b-1).abs().le(TOL)
        nominal = d.track.replace("weak", "memory")+d.k.fillna(0).astype(int).astype(str)
        assert d.recovered.equals(eligible & d.waveform.eq(nominal))
        z = d[d.ppm.eq(10000)].groupby(["waveform", "track"])[["passed", "recovered"]].sum()
        if name == "injections":
            assert [z.loc[(wave, "memory"), "passed"]
                    for wave in ("iid", "persistent", "sine")] == [23, 17, 24]
            assert z.loc[("memory3", "memory"), "recovered"] == 9
        else:
            assert [z.loc[(wave, "weak"), "passed"] for wave in ("iid", "persistent", "sine")] == [0, 0, 16]
            assert [z.loc[(wave, "weak"), "recovered"] for wave in ("memory3", "memory4")] == [26, 20]
            assert [z.loc[(wave, "frame"), "recovered"] for wave in ("frame3", "frame4")] == [28, 25]
        assert not d[d.track.eq("frame") & ~d.waveform.isin(["frame3", "frame4"])].passed.any()
    d = read("spectrum")
    assert len(d) == 32*len(TESTS) and d.TICID.nunique() == 32 and seen.isdisjoint(d.TICID)
    for _, rows in d.groupby("TICID"):
        assert list(zip(rows.waveform, rows.ppm)) == TESTS
    keep = d.passed & d.concentration_a.le(.45) & d.concentration_b.le(.45)
    assert keep.equals(d.retained) and d.exact.equals(keep & d.recovered)
    oscillations = d.waveform.isin(["sine", "modes"])
    assert (d.passed[oscillations].sum(), keep[oscillations].sum()) == (38, 3)
    assert d.recovered.sum() == d.exact.sum() == 82
    assert list(d.TICID[keep & d.waveform.eq("untouched")]) == [WASP]
    assert concentration(np.cos(2*np.pi*np.arange(64)[None, :]/8)) > .99999
    assert .12 < concentration(np.eye(64)) < .13


def payload():
    for k in (3, 4):
        rng = np.random.default_rng(411)
        sym, _ = alphabet("memory"+str(k), 512, 1, rng)
        replay = np.random.default_rng(411)
        replay.integers(k, size=512)
        np.testing.assert_array_equal(decode(sym, k), replay.integers(2, size=512)[2:])
    d = read("payload")
    key = ["TICID", "waveform", "ppm"]
    trials = read("spectrum")
    x = trials[trials.waveform.isin(["memory3", "memory4"])]
    assert len(d) == len(x) == 128
    assert d.set_index(key).acquired.sort_index().equals(x.set_index(key).exact.sort_index())
    counts = d[["correct", "wrong", "invalid", "unobserved"]]
    assert counts.ge(0).all().all() and counts.sum(axis=1).equals(d.sent)
    assert d.loc[~d.acquired, "unobserved"].equals(d.loc[~d.acquired, "sent"])
    assert d.groupby("TICID").sent.nunique().eq(1).all()
    totals = summarize(d)
    assert list(totals.correct) == [36363, 51788, 18711, 42768]
    assert list(totals.wrong) == [2670, 1443, 2969, 1719]
    assert totals.sent.eq(91903).all() and (totals.xs(10000, level="ppm").error < .10).all()


def paired_delivery():
    d = read("ablation")
    totals = check_arms(d)
    assert totals.sent.eq(367612).all()
    assert list(totals.loc[["tent", "plain", "shuffled"], "correct"]) == [149630, 152300, 154441]
    assert list(totals.loc[["tent", "plain", "shuffled"], "acquired"]) == [82, 84, 82]
    host = d.groupby(["TICID", "arm"])[["correct", "sent"]].sum().unstack()
    assert len(host) == 32
    idx = np.random.default_rng(55031).integers(32, size=(20000, 32))
    for arm, interval in [("plain", [-1.18, 2.77]), ("shuffled", [-1.61, 4.41])]:
        difference = (host.correct[arm]-host.correct.tent).to_numpy()[idx].sum(axis=1)
        change = 100*difference/host.sent.tent.to_numpy()[idx].sum(axis=1)
        q = np.quantile(change, [.025, .975])
        np.testing.assert_allclose(q, interval, atol=.005)
        print(arm, "paired host resampling range in percentage points", q.round(2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the offline checks")
    for group in ("old", "nearby"):
        lock(HERE/(group+"_lock.json"), inputs(group))
    for name, fields in [("revision", EXTRA), ("confirm", CHECKPOINT),
                         ("spectrum", INPUTS), ("followup", FOLLOWUP), ("payload", PAYLOAD),
                         ("ablation", ABLATION)]:
        lock(HERE/(name+"_lock.json"), fields)
    subprocess.run([sys.executable, "-m", "unittest", "test_markov"], cwd=HERE, check=True)
    old = survey("old", "AB")
    new = survey("nearby", "ABC")
    assert old.isdisjoint(new) and new == survey("nearby_weak", "ABC")
    periods.verify()
    stellar()
    challenges()
    payload()
    paired_delivery()
    print("Verified 775 development targets, 182 nearby systems, stellar controls and 1,216 paired trials.")
