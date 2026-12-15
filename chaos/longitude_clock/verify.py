"""Offline check of the sky scan, exact lag-selection logic and all saved replays."""
import argparse
import csv
from study import run, save, summarize
from lock import HERE
from measure import N, STAGES, positions, trials
from search import P, M, TOL, all_scores, robust, match, fold, winner
import numpy as np


def require(test, name):
    if not test:
        raise ValueError(f"Verification failed for {name}")


def check_numerics():
    # A direct non-FFT calculation checks padding, ragged periods and both bands.
    rng = np.random.default_rng(2781)
    z = robust(rng.standard_normal((2, N)))
    scores = all_scores(z)
    for k, p in enumerate(P):
        lags = range(p, N, p)
        pairs = sum(N-d for d in lags)
        direct = sum((z[:, :-d] * z[:, d:]).sum(axis=1) for d in lags)
        require(pairs == M[k], "pair count")
        np.testing.assert_allclose(scores[:, k], direct / np.sqrt(pairs), atol=1e-10)
        a, statistic = fold(z, p)
        np.testing.assert_allclose(statistic, scores[:, k], atol=1e-10)
        if p in (25, 50, 73, 100, 127):
            b = np.roll(a, 9, axis=-1)
            aligned = match(a, b)
            brute = [np.sum(a * np.roll(b, -s, axis=-1), axis=-1).min() for s in range(p)]
            np.testing.assert_allclose(aligned, brute, atol=1e-12)
            require(winner(aligned) == 9, "signed phase alignment")
    np.testing.assert_array_equal(robust(np.ones_like(z)), np.zeros_like(z))


def check_replays():
    with (HERE / "trials.csv").open(newline="") as f:
        saved = list(csv.DictReader(f))
    require(len(saved) == 168, "number of replays")
    with (HERE / "scan.csv").open(newline="") as f:
        ctl = {(int(r["period"]), r["stage"]): float(r["control_rank"])
               for r in csv.DictReader(f) if r["method"] == "primary"}
    peaks = positions()
    replays = ((t, *trial) for t in range(12) for trial in trials(peaks, t))
    rows = []
    for (t, kind, bins, p, x), r in zip(replays, saved, strict=True):
        check = (int(r["trial"]), r["condition"], int(r["bins"]), int(r["input_period"]))
        require(check == (t, kind, bins, p), "perturbation metadata")
        joint = all_scores(robust(x)).min(axis=1)
        k = winner(joint[0])
        period = int(P[k])
        require(period == int(r["period"]), "blind period choice")
        for j, stage in enumerate(STAGES):
            require(int(P[winner(joint[j])]) == int(r["best_" + stage]), "later best period")
            require(abs(joint[j, k] - float(r["score_" + stage])) < 1e-9, "lag score")
            require(ctl[period, stage] == float(r["control_" + stage]), "displaced window")
        aliases = [q for q in P if q != period and (period % q == 0 or q % period == 0)]
        ok = all(joint[1:, k].sum() > joint[1:, q-16].sum() + TOL for q in aliases)
        ranks = all(float(r["rank_" + s]) <= 0.01 for s in STAGES)
        veto = sum(ctl[period, s] <= 0.01 for s in STAGES) >= 2
        clock = ok and ranks and not veto
        shape = clock and all(float(r["shape_rank_" + s]) <= 0.01 for s in "BC")
        for key, val in dict(clock=clock, shape=shape, alias_ok=ok, ranks_ok=ranks,
                             control_veto=veto).items():
            require(str(val) == r[key], "pass criteria")
        rows.append(dict(condition=kind, bins=bins, input_period=p,
                         period=period, clock=clock, shape=shape))
    save("summary", summarize(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Recompute all injection permutations.")
    args = parser.parse_args()
    run(full=args.full)
    check_numerics()
    check_replays()
    print("Verified 3 sky reductions and 168 replays." +
          (" Recomputed all replay permutations." if args.full else " Used saved replay ranks."))
