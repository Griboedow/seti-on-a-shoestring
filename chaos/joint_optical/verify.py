"""Check the frozen fits, decisions, auxiliary observations and synthetic cases offline."""
import gzip
import json
from itertools import product

import numpy as np
import pandas as pd

from survey import HERE, candidates, manifests, verify_lock
from receiver import Exposure, codes, extract, score, TOL
from challenge import CASES, add, integrate, latent, selection, stream
from persistence import TIC, SECTORS, hashes, plan


def table(name):
    return pd.read_csv(HERE/(name+".csv"))


def usable(x):
    return x[x.status == "usable"].copy()


def test_detector():
    np.testing.assert_allclose(integrate(np.array([1., -1.]), np.array([-.5, 1., 3.]),
                                         np.array([.5, 1., 1.5])), [1., 0., -1.])
    # Each retained chunk starts at a known absolute symbol number despite gaps.
    rng = np.random.default_rng(5151)
    pos = np.arange(0, 40, 2)*64
    levels = stream(2800, 7, 1, .41, "tent", rng)
    y = levels[pos[:, None]+np.arange(64)]
    decisions = codes(np.stack((y, y, rng.normal(size=y.shape))), pos)
    assert (decisions["width"], decisions["parity"], decisions["offset"], decisions["bad"]) == (7, 1, 0, 0)
    assert decisions["code"]
    assert codes(np.stack((y, y, y)), pos, decisions)["code"] is False
    cad = np.delete(np.arange(64*5*12), 75)
    obs = Exposure(cad, cad+.5, np.ones((3, len(cad))), .95)
    _, kept = extract(obs, dict(period=5, phase=0))
    assert kept.tolist() == list(range(64, 64*12, 64))
    # A re-acquired clock, unseen waveform and new phases on two pure test records.
    k = np.arange(19000)
    v = Exposure(k, k+.5, 1+rng.normal(0, .00001, (3, len(k))), .95)
    true = latent(11249)
    a, m = score(add(v, 11249, 0, "tent", 10000))
    b, _ = score(add(v, 11249, 1, "tent", 10000), a, m)
    assert b["joint"] and (a["width"], a["parity"]) == true[1:3]
    assert abs(b["period"]/(1.003*true[0])-1) <= TOL


def recompute(d):
    assert (d.chunks >= 8).all() and (d.words >= 40).all()
    assert ((d.power >= 20) & (2*d.sky_power < d.power)).equals(d.clock.astype(bool))
    np.testing.assert_allclose(d.loss, d.bad/d.words, atol=1e-11)
    assert ((d.bad <= .18*d.words) & (d.raw_bad <= .18*d.words) &
            (d.sky_bad >= .30*d.words) & (d.imbalance <= .15)).equals(d.code.astype(bool))
    if "pdc" in d:
        gain = np.minimum.reduce([d[k] - np.maximum(0, np.maximum(d[k+"_rev"], d.sky))
                                  for k in ("pdc", "sap")])
        np.testing.assert_allclose(d.score, gain, atol=1e-11)
        assert np.array_equal(d.law, gain >= .025)


def check_survey():
    verify_lock()
    bank = json.loads(gzip.decompress((HERE/"models.json.gz").read_bytes()))
    train, f, b = [table(k) for k in ("training", "forecast", "validation")]
    assert len(train) == 2182 and len(f) == len(bank) == f.TICID.nunique() == 775 and len(b) == 2453
    for stage, d in zip(("A", "B"), (train, b), strict=True):
        expected = manifests(stage)
        assert list(zip(expected.TICID, expected.sector)) == list(zip(d.TICID, d.sector))
        recompute(usable(d))
    assert (train.groupby("TICID").sector.max() < b.groupby("TICID").sector.min()).all()
    a = usable(train)
    assert (a.votes == a[["clock", "law", "code"]].astype(int).sum(axis=1)).all()
    for tic, group in a.groupby("TICID"):
        winner = candidates(group.to_dict("records"))
        frozen, fit = bank[str(tic)]
        assert fit is not None and len(fit) == 3
        assert all(winner[k] == frozen[k] for k in ("TICID", "sector", "votes", "width", "parity"))
    assert len(usable(f)) == 598 and len(a) == 1613 and a.votes.max() == 1
    assert (f.votes == 1).sum() == 5
    u = usable(b)
    prior = f.set_index("TICID").loc[u.TICID].reset_index(drop=True)
    u = u.reset_index(drop=True)
    assert prior.status.eq("usable").all()
    for key in ("width", "parity"):
        assert (u[key] == prior[key]).all()
    np.testing.assert_allclose(u.period_error, abs(u.period/prior.period-1), atol=1e-11)
    for k in ("law", "code", "clock"):
        expected = u[k].astype(bool) & prior[k].astype(bool)
        if k == "clock":
            expected &= u.period_error <= TOL
        assert (expected == u[k+"_pair"]).all()
    assert (u.joint == (u.clock_pair & u.law_pair & u.code_pair)).all()
    assert len(u) == 2029 and u.TICID.nunique() == 585 and not u.joint.any()
    assert u.loc[u.code_pair == True, "TICID"].tolist() == [TIC]
    assert not u.clock_pair.any() and not u.law_pair.any()
    assert u.groupby("sample").TICID.nunique().to_dict() == {"hosts": 217, "replay": 156, "new": 212}
    assert (u.period_error <= TOL).sum() == 23
    print(len(f), "targets,", u.TICID.nunique(), "evaluable,", len(u), "B records, no joint hit.")


def check_challenge():
    d = table("injections")
    ids = {x["TICID"] for x, _ in selection()}
    assert len(d) == 288 and set(zip(d.TICID, d.waveform, d.ppm)) == {
        (i, k, v) for i in ids for k, v in CASES}
    assert d.joint.equals(d.clock_pair & d.law_pair & d.code_pair)
    correct = ((d.period_a/d.period-1).abs() <= TOL) & ((d.period_b/d.period/1.003-1).abs() <= TOL)
    assert d.correct_periods.equals(correct)
    assert d.recovered.equals(d.joint & correct & (d.width == d.width_a) &
                              (d.parity == d.parity_a) & d.waveform.isin(["tent", "zigzag"]))
    assert d.groupby(["waveform", "ppm"]).joint.sum().loc[CASES].tolist() == [1, 5, 15, 6, 0, 0, 0, 0, 0]
    assert d.recovered.sum() == d.joint.sum() == 27
    print("All 288 trials, four coded conditions and five controls verified.")


def check_star():
    assert json.loads((HERE/"extra_lock.json").read_text()) == hashes()
    s = table("singles")
    assert s.loc[s.recurs, "TICID"].tolist() == [TIC]
    assert s.loc[s.recurs, ["bad", "words", "A_as_low", "B_as_low"]].values.tolist() == [[25,192,53,403]]
    x = table("extra")
    assert x.status.eq("ok").all() and x.TICID.eq(TIC).all() and x.sha256.nunique() == 6
    for r, f in zip(plan(), x.itertuples(), strict=True):
        assert (r.sector, r.Camera, r.CCD) == (f.sector, f.camera, f.ccd)
    d = table("persistence")
    assert len(d) == 30 and d.status.eq("usable").all()
    assert set(zip(d.sector, d.minutes)) == set(product(SECTORS, d.minutes.unique()))
    recompute(d)
    assert (d.gain >= .025).equals(d.law) and not d.law.any() and not d.clock.any()
    assert (d.loss <= .18).equals(d.pdc_pass)
    for w in (5, 6, 7, 8):
        expected = .5 if w % 2 else (1-(2*d.stay-1)**(w//2))/2
        np.testing.assert_allclose(d["expected"+str(w)], expected, atol=1e-11)
    original, probes = d[~d.probe].set_index("sector"), d[d.probe]
    assert len(original) == 6 and original.code.all()
    assert (probes.pdc_pass.sum(), probes[probes.pdc_pass].sector.nunique()) == (8, 5)
    assert (probes.code.sum(), probes[probes.code].sector.nunique()) == (6, 4)
    words = pd.read_csv(HERE/"words.csv", dtype={"word": str})
    assert len(words) == 384 and words.groupby("sector").word.nunique().eq(64).all()
    assert all(r.ones == r.word.count("1") and r.even == (r.ones % 2 == 0) and
               r.constant == (r.ones in (0, 6)) for r in words.itertuples())
    assert words.groupby("sector")["count"].sum().equals(original.words)
    assert words[~words.even].groupby("sector")["count"].sum().equals(original.bad)
    assert words.groupby("ones")["count"].sum().tolist() == [265, 28, 43, 28, 33, 36, 272]
    print("Six new sectors, 30 durations and 705 checked words verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test_detector()
    check_survey()
    check_challenge()
    check_star()
