"""Exploratory detector controls. Reuse 2017-derived scenes, no extra sky measurements."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from detector import analyze, configuration, likelihood, rotate
from survey import local
from challenge_motion import STAGES, TARGETS, scene

CASES = ("steady", "positive", "gaussian", "angle", "clipped", "long_shift", "iid")
JOBS = [(name, i) for i in range(24, 48) for name in TARGETS]
OUTPUT = HERE / "stress.csv"


def fields(m, i, j, a):
    """The first five multipliers use neither symbol boundaries nor payload labels."""
    rng = np.random.default_rng([905113, i, j, a])
    g = gaussian_filter1d(rng.standard_normal(len(m["t"])), .45*m["width"], mode="reflect")
    g /= np.std(g)
    h = np.tanh(2*g)
    rms = np.sqrt(np.mean(h*h))
    multipliers = dict(steady=1, positive=(1+.85*h)/np.sqrt(1+.85**2*rms**2),
                       gaussian=g, angle=np.exp(1j*1.50*h), clipped=h/rms,
                       long_shift=m["bits"], iid=m["bits"])
    assert np.min(multipliers["positive"]) > 0 and np.min(multipliers["angle"].real) > 0
    source = m["s"][1]
    delayed = np.roll(source, m["delay"], axis=1)
    delayed[:, :m["delay"]] = 0
    # The long shift exchanges independent simulated blocks 0..7 and 8..15.
    # This is an out-of-bank reference, not a fully independent second source.
    shifted = np.roll(delayed, 4096, axis=1)
    return {case: source+m["n"]+.4*m["phase"]*b*(shifted if case == "long_shift" else delayed)
            for case, b in multipliers.items()}


def trial(job):
    name, i = job
    j = list(TARGETS).index(name)
    stages = [scene(name, i, stage) for stage in STAGES]
    x = [fields(m, i, j, a) for a, m in enumerate(stages)]
    rows = []
    m = stages[0]
    for case in CASES:
        cfg = None
        keep, track = True, True
        free, scores = [], []
        for y in x:
            r = analyze(y[case], cfg)
            best = likelihood(rotate(y[case], r))
            if cfg is None:
                cfg = configuration(r)
            keep &= local(r, cfg[3])
            track &= r["delay"] == m["delay"] and abs(r["hz"]-m["hz"]) < .1
            free.append(best["width"])
            scores.append(r["score"])
        agree = all(w == cfg[3] for w in free)
        rows.append(dict(name=name, trial=i, case=case, injected_lag=m["delay"],
                         scale=m["width"], fitted_lag=cfg[0], fit_width=free[0],
                         near_width=free[1], far_width=free[2], tracked=bool(track),
                         consistent=agree, local=bool(keep), gate=bool(keep and agree),
                         weakest_score=min(scores)))
    return rows


def totals(table):
    return table.groupby("case", sort=False).agg(
        trials=("trial", "size"), tracked=("tracked", "sum"),
        consistent=("consistent", "sum"), gate=("gate", "sum"))


def check(all_trials=False):
    """Verify all saved outcomes and rerun two examples, or all 96 matched sets."""
    table = pd.read_csv(OUTPUT)
    assert list(table[["name", "trial", "case"]].itertuples(index=False, name=None)) == [
        (*job, case) for job in JOBS for case in CASES]
    assert np.isfinite(table.weakest_score).all()
    same = (table.fit_width == table.near_width) & (table.fit_width == table.far_width)
    assert np.array_equal(table.consistent, same)
    assert np.array_equal(table.gate, table.local & same)
    assert (table.loc[table.gate, "weakest_score"] >= .16).all()
    assert totals(table).gate.to_dict() == dict(steady=0, positive=0, gaussian=56, angle=24,
                                               clipped=64, long_shift=0, iid=83)
    # The two original controls must match the existing held-out simulations by case.
    primary = pd.read_csv(HERE / "trials.csv")
    for case in ("iid", "steady"):
        baseline = primary[(primary.case == case) & (primary.amplitude == .4)]
        match = table[table.case == case].merge(baseline, on=["name", "trial"], validate="1:1")
        assert len(match) == 96
        assert np.array_equal(match.gate_x, match.gate_y)
        assert np.array_equal(match.tracked_x, match.tracked_y)
    if all_trials:
        compare(replay(), table)
    else:
        for job in [("W1665", 25), ("W1720", 24)]:
            compare(pd.DataFrame(trial(job)),
                    table[(table.name == job[0]) & (table.trial == job[1])].reset_index(drop=True))
    return totals(table)


def compare(x, saved):
    pd.testing.assert_frame_equal(x, saved, check_exact=False, check_dtype=False,
                                  rtol=2e-6, atol=1e-8)


def replay():
    with ProcessPoolExecutor(max_workers=2) as pool:
        return pd.DataFrame([r for group in pool.map(trial, JOBS) for r in group])


if __name__ == "__main__":
    if not OUTPUT.exists():
        replay().to_csv(OUTPUT, index=False, lineterminator="\n")
        print(check())
    else:
        print(check("--all-trials" in sys.argv))
