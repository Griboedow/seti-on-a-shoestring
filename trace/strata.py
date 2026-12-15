"""Retrospective per-block calibration when structured interference sets the global floor."""

import numpy as np
import pandas as pd

from injections import free, heights
from matched import EDGE, FAMILIES
from predict import NATIVE, ROOT
from retrieve import BLOCKS, LOCATIONS, raw, verify_freeze
from search import RANDOM, SEED, load


def alternate(trials):
    rng = np.random.default_rng(SEED)
    full = np.full(RANDOM, -np.inf)
    nulls = {}
    summaries = []
    for b in BLOCKS:
        scope = trials[trials.block == b]
        n = NATIVE - 2 * EDGE
        delta = rng.integers(1, n, size=(RANDOM, 1))
        each = np.full(RANDOM, -np.inf)
        for family in FAMILIES:
            sub = scope[scope.model == family]
            detail = load(f"{b}_{family}", 3)
            shifted = detail["z"][
                (sub["index"].to_numpy()[None, :] - EDGE + delta) % n + EDGE
            ]
            score = np.minimum(sub.z1.to_numpy(), sub.z2.to_numpy())
            each = np.maximum(each, np.minimum(score[None, :], shifted).max(axis=1))
        full = np.maximum(full, each)
        nulls[b] = np.sort(each)
        top = scope.minimum.max()
        adjusted = np.minimum(
            1.0,
            len(BLOCKS)
            * (1 + RANDOM - np.searchsorted(nulls[b], scope.minimum, side="left"))
            / (RANDOM + 1),
        )
        passed = (
            (adjusted <= 0.025)
            & (scope.minimum >= 3)
            & (scope[["positive1", "positive2", "positive3"]].min(axis=1) >= 10)
        )
        summaries.append(
            {
                "block": b,
                "strongest": top,
                "q975": np.quantile(each, 0.975),
                "p_adj_min": adjusted.min(),
                "passing": passed.sum(),
            }
        )
    np.testing.assert_allclose(
        full, pd.read_csv(ROOT / "null_maxima.csv").maximum.to_numpy(), atol=2.0e-8
    )
    d = pd.DataFrame(summaries)
    d.to_csv(ROOT / "block_controls.csv", index=False, float_format="%.8f")
    print(d.round(4).to_string(index=False), flush=True)
    return nulls


def main():
    verify_freeze()
    training = pd.read_csv(LOCATIONS)
    tests = training.merge(
        pd.read_csv(ROOT / "validation.csv"),
        on=["block", "model", "rank"],
        validate="one_to_one",
    )
    nulls = alternate(tests)
    rng = np.random.default_rng(41151226)
    rows = []
    for block in BLOCKS:
        powers = [raw(block, i)[1] for i in (1, 2, 3)]
        rows.extend(
            free(
                block,
                powers,
                rng,
                heights(),
                training,
                nulls[block],
                multiplier=len(BLOCKS),
            )
        )
        print("Calibrated separately", block, flush=True)
    df = pd.DataFrame(rows)
    table = df.groupby(["block", "fraction"], as_index=False).agg(
        n=("trial", "size"),
        passed_training=("training", "sum"),
        n_recovered=("recovered", "sum"),
        recovery=("recovered", "mean"),
    )
    table.to_csv(ROOT / "block_sensitivity.csv", index=False, float_format="%.7f")
    print(df.groupby("fraction").recovered.mean())


if __name__ == "__main__":
    main()
