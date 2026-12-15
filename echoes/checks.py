"""Regression and numerical checks for the supplied archive snapshot."""
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

import analysis as a
from extract import PROJ, XX, RAD
from injections import impulse
from replay import manifests, verify
from sources import sample


def numerical():
    np.testing.assert_allclose(PROJ, PROJ.T, atol=1e-12)
    np.testing.assert_allclose(PROJ @ PROJ, PROJ, atol=1e-12)
    for order in (0, 1, 2):
        np.testing.assert_allclose(PROJ @ (XX ** order), 0., atol=1e-12)
    y = np.zeros((2, 1, 2 * RAD + 1))
    y[:, 0, RAD + XX] = [0, 0, 0, 1, 18, 8, 3, 1, 0]
    amp = a.profiles(y)[1]
    injected = impulse(y, 21)
    y[:, 0] += .2 * injected
    y[:, 0] += .1 * impulse(y, -31)
    # The negative-lag synthetic pulse has a tail that would overlap the
    # primary. Test both signs with a finite-support copy instead.
    y[:, 0, RAD - 31 + 5:RAD - 4] = 0.
    for sign, lag, ratio in [(1, 21, .2), (-1, 31, .1)]:
        response = a.response(y, sign=sign)
        np.testing.assert_array_equal(a.LAGS[response.argmax(axis=1)], [lag, lag])
        np.testing.assert_allclose(response.max(axis=1) / amp, ratio, atol=1e-10)
    rng = np.random.default_rng(42)
    z = rng.normal(size=(6, len(a.LAGS)))
    g = np.array([3, 3, 4, 4, 5, 6])
    m = a.matrix(z, np.full(len(g), 10.), g)
    assert m.shape == (4, 3, 17)
    np.testing.assert_allclose(m.mean(axis=2), 0., atol=1e-12)
    np.testing.assert_allclose(np.sum(np.mean(m ** 2, axis=2), axis=0), 1.)
    roll = np.roll(z.reshape(6, 3, 17), 3, axis=2).reshape(z.shape)
    np.testing.assert_allclose(a.matrix(roll, np.full(len(g), 10.), g),
                               np.roll(m, 3, axis=2), atol=1e-12)


def snapshot():
    for rec in json.loads(Path("source.json").read_text()):
        raw = gzip.decompress(Path(rec["dataset"] + ".tsv.gz").read_bytes())
        assert hashlib.sha256(raw).hexdigest() == rec["sha256"]
    universe, _ = sample()
    targets = pd.read_csv("targets.csv")
    assert len(universe) == 127
    assert set(universe.query("early >= 50").index) == set(targets.Name)
    assert targets.keep.sum() == a.N_FIELDS
    products = manifests()
    assert products.groupby("cadence").size().to_dict() == {20: 16, 120: 150}
    for row in products.itertuples():
        verify(row)
    events, y, names = a.data()
    more = pd.read_csv("additional_events.csv")
    all_events = pd.concat([events, more], ignore_index=True)
    assert not all_events.duplicated(["tic", "sector", "cadence_number"]).any()
    assert (events.query("half == 'early'").sector <= 26).all()
    assert events.query("half == 'late'").sector.between(27, 76).all()
    assert more.sector.between(77, 109).all()
    assert all_events.groupby(["tic", "sector"]).cadence_number.diff().dropna().min() >= 65
    assert len(events) == 522 and len(more) == 109 and len(names) == 7
    assert int(sum(pd.read_csv(f).clean.sum() for f in
                   ["coverage.csv", "additional_coverage.csv"])) == 2444270
    v = pd.read_csv("validation.csv")
    assert set(v.name) == set(names) and (v.n_early.sum(), v.n_late.sum()) == (128, 189)
    for rec in v.itertuples():
        for half in ("early", "late"):
            ids = a.ids(events, rec.name, half)
            k = y[ids]
            mat = a.matrix(a.response(k), a.profiles(k)[1], a.grouped(events.iloc[ids]))
            actual = a.score(mat)
            i = rec.lag_cadences - a.LAGS[0]
            if half == "early":
                assert i == actual.argmax()
            np.testing.assert_allclose(actual[i], getattr(rec, half + "_score"), atol=1e-8)
    np.testing.assert_allclose(v.p_bonferroni_25, np.minimum(v.p_late * a.N_FIELDS, 1.))
    assert np.isclose(v.p_late.min(), .45145)
    check = pd.read_csv("additional_check.csv")
    assert len(check) == 4 and check.enough.all()
    assert np.isclose(check.p.min(), .15635)
    inj = pd.read_csv("injections.csv.gz")
    assert (inj.correct == ((inj.lag_min - inj.chosen_min).abs() <= 1.)).all()
    assert (inj.recovered == (inj.correct & (inj.validation_p_if_correct * a.N_FIELDS < .05))).all()
    n = inj.groupby(["offset_bins", "ratio"]).recovered.sum().to_list()
    assert n == [0, 0, 3, 183, 356, 0, 0, 0, 61, 313]


if __name__ == "__main__":
    numerical()
    snapshot()
    print("Waveform, lag, grouping, provenance, split and recovery checks passed.")
