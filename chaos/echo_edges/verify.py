"""Audit every edge decision and replay at least one matched comparison group."""
import sys
import pandas as pd
import numpy as np
from edges import HERE, JOBS, CASES, STAGES, pin, summary, replay, trial, boundary


def verify(full=False):
    pin()
    df = pd.read_csv(HERE/"trials.csv")
    assert list(df[["name", "trial", "case", "amp"]].itertuples(index=False, name=None)) == [
        (*job, kind, a) for job in JOBS for kind, a in CASES]
    accepted, irregular = df.original.copy(), np.ones(len(df), bool)
    for stage in STAGES:
        within, across, periodic = [df[stage+"_"+k] for k in ("within", "across", "periodic")]
        assert np.isfinite(np.stack([within, across, periodic])).all()
        edge = (within >= .25) & (within-across >= .20) & (abs(across) <= .25)
        assert np.array_equal(edge, df[stage+"_edge"])
        accepted &= edge
        irregular &= periodic < .60
    assert np.array_equal(accepted, df.boundary)
    assert np.array_equal(accepted & irregular, df.final)
    assert np.array_equal(df.final & df.track & df.true_clock & (df.scale == df.selected), df.exact)
    table = summary(df)
    pd.testing.assert_frame_equal(table, pd.read_csv(HERE/"summary.csv"))
    assert not df.query("case in ['steady','angle','gaussian','clipped','sine','absent']").final.any()
    assert df.query("case == 'counter'").final.sum() == 16
    # Synthetic limits at a known width. The gate must preserve a fresh binary
    # train and identify short repetition in a clocked deterministic train.
    rng = np.random.default_rng(16)
    u = np.repeat(rng.choice([-1., 1.], 500), 16)+.07j*rng.normal(size=8000)
    q = boundary(u, 16)
    assert q["edge"] and q["periodic"] < .60
    timer = np.repeat(np.tile([1., 1., -1., 1., -1., -1., 1., -1.], 60), 16)
    assert boundary(timer+.02j*rng.normal(size=timer.size), 16)["periodic"] > .99
    if full:
        pairs = [(replay(), df)]
    else:
        pairs = [(pd.DataFrame(trial((k, i))),
                  df[(df.name == k) & (df.trial == i)].reset_index(drop=True))
                 for k, i in [("W1665", 63), ("S1665", 77)]]
    for ref, observed in pairs:
        pd.testing.assert_frame_equal(ref, observed, check_exact=False, atol=1e-8, rtol=2e-6)
    print("Echo edges: 1,440 trials, 4,320 boundary decisions and periodicity controls verified.")


if __name__ == "__main__":
    verify("--all-trials" in sys.argv)
