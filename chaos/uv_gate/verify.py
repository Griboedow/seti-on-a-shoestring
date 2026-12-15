"""Replay decisions from measured arrays and optionally recheck all fourteen FITS files."""
import argparse
import json

import numpy as np
import pandas as pd

from audit import AUDIT, audit
from receiver import WIDTHS, starts
from run import sweep
from source import DESIGN, CHOICE, FINAL, HERE, GROUP, pin, read, reduce


def alternate_check(rate, w):
    # Independent integral by prefix sums, using the decision bits themselves.
    origin = np.arange(len(rate)-12*w+1)
    clock = origin[:, None]+2*w*np.arange(6)
    integral = np.r_[0., np.cumsum(rate)]
    scores = []
    for bit in (0, 1):
        chosen = clock+w*((np.arange(6)+bit) % 2)
        value = integral[chosen+w]-integral[chosen]
        d = np.log(value[:, 1:]/value[:, :-1])**2
        margin = 2*d[:, ::2].sum(1)-3*d[:, 1::2].sum(1)
        scores.append((1+(1-2*bit)*np.sign(margin))/2)
    point = np.mean(scores, axis=0)
    return point.mean(), point[::12*w].mean()


def verify(cache):
    for name, names in [("plan", DESIGN), ("choice_lock", CHOICE),
                        ("receipt", FINAL), ("audit_lock", AUDIT)]:
        pin(name+".json", names)
    results = sweep()
    details = pd.read_csv(HERE/"exposures.csv").set_index(["exposure", "tick_s"])
    flags = pd.read_csv(HERE/"headers.csv").set_index("exposure")
    n, last = 0, -np.inf
    for part in GROUP:
        if cache:
            reduce(part)
        for exp, m in read(part):
            key = f"S{exp:03}"
            assert m[0, 0] > last+10
            last = m[0, -1]
            n += len(m[0])
            assert (m[1:3] > 0).all() and np.isfinite(m).all()
            assert np.ptp(m[3]) == 0
            meta = flags.loc[key]
            assert meta.samples == m.shape[1] and meta.exposure_s == 4400 and meta.delta_s == 0
            assert meta.MOD8FLAG == int(exp <= 13)
            for w in WIDTHS:
                rec = details.loc[key, 10*w]
                expected = alternate_check(m[1], w)
                np.testing.assert_allclose(expected, [rec.energy, rec.aligned], atol=1e-10)
                assert rec.starts == rec.possible == m.shape[1]-12*w+1
                assert rec.disjoint == m.shape[1]//(12*w)
                # Omit every word touching a deliberately masked native bin.
                glitch = m.copy()
                glitch[1, 150] = np.nan
                z = np.arange(rec.possible)
                np.testing.assert_array_equal(starts(glitch, w), z[(z+12*w <= 150) | (z > 150)])
    assert n == 5604
    assert (results.zero == .5).all() and (results.background == .5).all()
    assert (results.selected == (results.tick_s == 80)).all()
    selected = results[results.selected].set_index("group")
    np.testing.assert_allclose(selected.energy, [.809672, .790417, .753727], atol=.00001)
    assert selected.disjoint.tolist() == [20, 16, 16]
    choice = json.loads((HERE/"decision.json").read_text())
    assert choice["groups"]["B"]["passed"] and not choice["groups"]["C"]["passed"]
    assert not choice["passed"]
    if cache:
        audit()
    print("Verified 5,604 measurements, 91 exposure-width combinations, controls and locks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", action="store_true", help="also check locally cached FITS files")
    verify(parser.parse_args().cache)
