"""Offline tests of the ephemeris mask, exposure coverage and published scores."""
from types import SimpleNamespace
import numpy as np
import pandas as pd

from diagnose import CASES, HERE, OLD, intact, kept, selection, summarize
from model import MIN


def synthetic():
    # The half-window is 0.08 day and one cadence. Test both sides of phase zero.
    planet = SimpleNamespace(pl_tranmid=2458999., pl_orbper=2., pl_trandur=2.4)
    t = 1999 + np.array([-4.08, -2.09, -.08, .08, .09, .5, 1., 1.99, 2.1])
    np.testing.assert_array_equal(kept(t, [planet], CASES["primary"]),
                                  [0, 1, 0, 0, 1, 1, 1, 0, 1])
    assert not kept(t, [planet], CASES["eclipses"])[6]
    assert not kept(t, [planet], CASES["quarters"])[5]
    assert kept(t, [planet], (1.,)).tolist() == kept(t, [planet], (0.,)).tolist()
    assert intact(np.arange(64*3*8), 3) == 8
    # A missing cadence discards one whole chunk, without joining either side.
    assert intact(np.delete(np.arange(64*3*8), 201), 3) == 7


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    synthetic()
    targets, cat = selection()
    saved = pd.read_csv(HERE/"targets.csv")
    scores = pd.read_csv(HERE/"visits.csv")
    keys = [(tic, stage, case) for tic in cat.tic.unique() for stage in "AB" for case in CASES]
    assert len(keys) == 208
    assert sorted(zip(scores.TICID, scores.stage, scores.case)) == sorted(keys)
    assert len(cat) == 9 and cat.tic.nunique() == 8
    assert (scores.removed.between(0, scores.samples)).all()
    assert (scores.removed.eq(0) == scores.case.eq("full")).all()
    assert (scores.chunks.ge(8) == scores.status.eq("usable")).all()
    assert (scores.state.eq("coverage") == scores.chunks.lt(8)).all()
    use = scores[scores.chunks >= 8]
    np.testing.assert_allclose(use.margin, np.minimum(use.pdc, use.sap)-np.maximum(use.sky, 0),
                               rtol=0, atol=2e-12)
    assert (use["mode"] == use.period).all() and use.agrees.eq(True).all()
    assert (scores.passed == scores.margin.ge(MIN)).all()
    assert (scores.passed == scores.state.eq("pass")).all()
    assert (use.state.eq("margin") == use.margin.lt(MIN)).all()
    b = scores[scores.stage == "B"]
    unmasked = b[b.case == "full"].set_index("TICID").sort_index()
    old = pd.read_csv(OLD/"old_B.csv")
    old = old[old.track == "memory"].set_index("TICID").loc[unmasked.index]
    cols = ["sector", "period", "chunks", "pdc", "sap", "sky", "margin"]
    np.testing.assert_allclose(unmasked[cols], old[cols], atol=1e-11, rtol=0)
    expected = summarize(targets, cat, scores)
    expected["planets"] = expected.planets.replace("", np.nan)
    pd.testing.assert_frame_equal(saved, expected, check_dtype=False, atol=1e-11, rtol=0)
    assert saved.state.value_counts().to_dict() == dict(no_ephemeris=18, margin=6, coverage=1, **{"pass": 1})
    selective = saved[saved.selective == True]
    assert len(selective) == 6 and selective.clear.sum() == 5 and saved.clear.sum() == 17
    shifts = b[b.case.str.startswith("shift") & b.TICID.isin(selective.TICID)]
    assert len(shifts) == 54 and shifts.passed.sum() == 41
    assert (shifts.groupby("TICID").margin.min() > selective.set_index("TICID").primary.sort_index()).all()
    assert b.loc[(b.case == "eclipses"), "state"].value_counts().to_dict() == {
        "margin": 4, "coverage": 3, "pass": 1}
    a = scores[(scores.stage == "A") & (scores.case == "primary")]
    assert a.state.value_counts().to_dict() == {"coverage": 3, "margin": 5}
    print("Verified 26 legacy crossings, 9 planets, 208 mask trials and six selective losses.")


if __name__ == "__main__":
    main()
