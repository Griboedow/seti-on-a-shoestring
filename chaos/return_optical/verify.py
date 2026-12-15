"""Offline reconciliation of all forecasts, secondary checks and challenges."""
from itertools import permutations
import numpy as np
import pandas as pd
from survey_paths import HERE, A_FILES, B_FILES, panel, lock, models
from signals import MASK, PERM, TRACKS, MIN_CHUNKS, histograms, choose, ordinal
from injections import FILES as TEST_INPUTS, TESTS, stream
from epochs import FILES as EPOCH_INPUTS
from orbit import FILES as ORBIT_INPUTS
from activity import weaker, STARS, laser, Map


def read(name):
    return pd.read_csv(HERE/(name+".csv"))


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2.e-10, rtol=2.e-10)


def orders():
    assert len(set(map(tuple, MASK))) == 76
    sets = set(map(tuple, MASK))
    for i, mask in enumerate(MASK):
        assert tuple(~mask) in sets and sum(mask) == 12
        for drop in range(4):
            q = np.delete(PERM[mask], drop, axis=1)
            ranks = [tuple(sorted(range(3), key=row.__getitem__)) for row in q]
            assert all(ranks.count(perm) == 2 for perm in permutations(range(3)))
        x = stream(mask, 256, np.random.default_rng(i))
        h = histograms(x.reshape(1, 1, -1), np.array([0]))
        assert h.sum() == 253 and h[..., mask].sum() == 253
    # Pure four-rank words in balanced proportions, with no bias in the sky.
    good = np.tile(PERM[MASK[0]], (16, 1))
    sky = np.tile(PERM, (8, 1))
    h = histograms(np.stack((good, good, sky)), np.zeros(192, dtype=int))
    assert choose(h, "stream") == 0
    z = ordinal(h, "stream", 0)
    assert z["margin"] > 0 and z["pdc"] == 1 and z["sky"] == .5
    assert histograms(np.ones((3, 10, 64)), np.zeros(10, dtype=int)).sum() == 0


def horizon(d):
    for name in ("pdc", "sap", "sky"):
        q = d[name+"_q1"]
        gap = np.minimum.reduce([q-.4, q-d[name+"_linear"]-.06, q-d[name+"_q16"]-.18])
        close(gap, d[name+"_gap"])
    close(np.minimum(d.pdc_gap, d.sap_gap), d.margin)
    if "passed" in d:
        assert d.passed.equals(d.margin.ge(0) & d.sky_gap.lt(0))


def observations():
    a, b, c = stages = [read(s) for s in "ABC"]
    bank = models()
    assert len(bank) == 320 and len(a) == 960
    for stage, d in zip("ABC", stages, strict=True):
        src = panel(stage)
        assert list(zip(d.TICID, d.sector, d.group, d.track)) == [
            (tic, r["sector"], r["group"], t) for tic, r in src.items() for t in TRACKS]
        ok = d.status.eq("usable")
        assert d.loc[ok, "chunks"].ge(MIN_CHUNKS).all() and not d.passed[~ok].any()
        assert np.array_equal(d.agrees[ok], (d.period[ok]/a.period[ok]-1).abs() <= .005)
        horizon(d[ok & d.track.eq("horizon")])
        r = d[ok & ~d.track.eq("horizon")]
        low = np.minimum(r.pdc, r.sap)
        score = np.minimum.reduce([low-.65, low-.62-np.maximum(0., r.sky-.5),
                                   r.alignment-.10, .12-r.triple, .40-r.inside])
        close(score, r.margin)
        assert np.array_equal(r.passed, (score >= 0) & r.agrees.astype(bool))
        assert r.words.ge(96).all() and r["mask"].between(0, 75).all()
        for row in d.itertuples():
            f = bank[str(row.TICID)].get(row.track)
            if stage == "A":
                assert (f is not None) == (row.status == "usable")
            else:
                assert (f is None) == (row.status == "no_A")
            if row.status == "usable":
                assert (f["mode"], f["mask"]) == (row.mode, row.mask)
    assert a.sector.lt(b.sector).all() and b.sector.lt(c.sector).all()
    assert [d.TICID[d.passed].tolist() for d in stages] == [[], [266593143], []]
    assert b.loc[b.passed, "track"].item() == "horizon"
    usable = a.status.eq("usable") & b.status.eq("usable") & c.status.eq("usable")
    near = weaker(a) & weaker(b)
    assert a.TICID[near].tolist() == a.TICID[near & weaker(c)].tolist() == STARS
    limited = usable & a.track.eq("horizon")
    for d in stages:
        for ch in ("pdc", "sap"):
            limited &= d[ch+"_q1"].ge(.4) & (d[ch+"_q1"]-d[ch+"_q16"]).ge(.18)
    for group, counts, short in [("active", [115, 115, 115], 24), ("hosts", [169, 171, 168], 5)]:
        sub = a.group.eq(group)
        assert [(sub & a.track.eq(t) & usable).sum() for t in TRACKS] == counts
        assert (sub & limited).sum() == short
    trim, controls = read("trim"), read("surrogates")
    assert trim.TICID.tolist() == STARS and trim.reached.tolist() == [1, 0, 0]
    horizon(trim)
    for t in trim.itertuples():
        x = controls[controls.TICID.eq(t.TICID)]
        assert list(x.draw) == list(range(99)) and t.kept == t.chunks-np.ceil(t.chunks/10)
        close(x.advantage, x.q1-x.linear)
        assert (x.advantage >= t.gain).sum() == t.reached
        close(x.mismatch.median(), t.mismatch)
        orig = c[c.track.eq("horizon") & c.TICID.eq(t.TICID)].iloc[0]
        close(orig.pdc_q1-orig.pdc_linear, t.gain)


def additional():
    epochs, orbit = read("epochs"), read("orbit")
    horizon(epochs)
    horizon(orbit)
    assert weaker(epochs).equals(epochs.weak) and weaker(orbit).equals(orbit.weak)
    assert len(epochs) == 224 and not epochs.duplicated(["TICID", "sector", "case"]).any()
    source = pd.read_csv(HERE.parent/"return_epochs"/"manifest.csv")
    for case, nums in [("full", [30, 4, 21]), ("shifted", [30, 4, 21]),
                       ("trim", [27, 1, 22]), ("period", [0, 2, 0])]:
        z = epochs[epochs.case.eq(case)]
        assert list(zip(z.TICID, z.sector)) == list(zip(source.TICID, source.sector))
        assert z.groupby("TICID").weak.sum().tolist() == nums
        assert z.passed.sum() == (6 if case == "trim" else 0)
    assert len(orbit) == 42 and not orbit.duplicated(["procedure", "model", "sector"]).any()
    for method in ("subtract", "alternate"):
        z = orbit[orbit.procedure.eq(method)]
        assert z.groupby("model").weak.sum().tolist() == [2 if method == "subtract" else 0, 0, 7]
        assert z.loc[z.model.eq("orbit"), "r2"].median() > .88
    check = orbit[(orbit.procedure == "subtract") & (orbit.model == "catalogue")
                  & (orbit.stage == "additional")]
    base = epochs[epochs.TICID.eq(269762258) & epochs.case.eq("period")]
    close(check.pdc_q1, base.pdc_q1)
    assert check.loc[check.weak, "sector"].tolist() == [66, 67]


def recovery():
    d = read("injections")
    assert d.TICID.nunique() == d.planted.nunique() == 24 and len(d) == 528
    assert d.groupby("group").TICID.nunique().tolist() == [12, 12]
    for _, x in d.groupby(["TICID", "track"]):
        assert list(zip(x.law, x.grid, x.ppm)) == TESTS
    valid = d.margin_A.ge(0) & d.margin_B.ge(0) & d.margin_C.ge(0)
    valid &= (d.period_B/d.period_A-1).abs().le(.005) & (d.period_C/d.period_A-1).abs().le(.005)
    assert valid.equals(d.passed)
    exact = valid & d.law.eq(d.track) & d.planted.eq(d["mask"])
    for s in "ABC":
        exact &= (d["period_"+s]/d["true_"+s]-1).abs().le(.005)
    assert exact.equals(d.exact)
    assert not d.loc[~d.law.isin(["stream", "frame"]), "passed"].any()
    assert d.passed.sum() == d.exact.sum()+2
    for law, totals in [("frame", [8, 10, 20]), ("stream", [5, 6, 12])]:
        assert d[d.law.eq(law)].groupby(["grid", "ppm"]).exact.sum().tolist() == totals
    bench = read("benchmark")
    assert len(bench) == 291 and not bench.duplicated(["source", "trial", "stage"]).any()
    close(bench.margin, np.minimum.reduce([bench.q1-.4, bench.q1-bench.linear-.06, bench.q1-bench.q16-.18]))
    assert bench.passed.equals(bench.margin.ge(0))
    assert bench.groupby(["source", "trial"]).passed.all().groupby(level=0).sum().to_dict() == {
        "laser": 1, "tent": 24, "linear": 0, "sine": 0, "flares": 0}
    if (HERE/"scratch"/"laser.npy").exists():
        # Independent projection onto the complement of a line.
        y = laser()[:9984].reshape(-1, 64)
        x = np.column_stack((np.ones(64), np.arange(64)))
        a, b, c = np.split(y-(x@np.linalg.lstsq(x, y.T, rcond=None)[0]).T, 3)
        for stage, ref, obs in [("B", a, b), ("C", a, c)]:
            z = bench[bench.source.eq("laser") & bench.stage.eq(stage)].iloc[0]
            close(Map(ref).predict(obs), [z.margin, z.q1, z.linear, z.q16])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for name, files in [("A", A_FILES), ("confirm", B_FILES),
                        ("activity", ["activity_plan.md", "confirm_lock.json"]),
                        ("epochs", EPOCH_INPUTS), ("orbit", ORBIT_INPUTS), ("injections", TEST_INPUTS)]:
        lock(name, files)
    orders()
    observations()
    additional()
    recovery()
    print("76 masks, 320 stars, 56 additional visits, 264 three-visit challenges and 97 benchmarks verified.")
