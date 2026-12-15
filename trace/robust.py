"""Diagnostic local-displacement null for the already specified free search."""

import numpy as np
import pandas as pd

from matched import EDGE
from predict import NATIVE, ROOT, STEP, F, hits
from retrieve import BLOCKS, LOCATIONS, verify_freeze
from search import RANDOM, load


def main():
    verify_freeze()
    df = pd.read_csv(LOCATIONS).merge(
        pd.read_csv(ROOT / "validation.csv"),
        on=["block", "model", "rank"],
        validate="one_to_one",
    )
    test = df.minimum.max()
    rng = np.random.default_rng(4131308)
    rows = []
    for limit in [10000, 50000, 150000]:
        inset = int(np.ceil(500 / STEP))
        upper = int(np.floor(limit / STEP))
        null = np.full(RANDOM, -np.inf)
        for block in BLOCKS:
            shift = rng.integers(inset, upper + 1, size=(RANDOM, 1)) * rng.choice(
                [-1, 1], size=(RANDOM, 1)
            )
            for family, sub in df[df.block == block].groupby("model"):
                pos = sub["index"].to_numpy()[None, :]
                z = load(f"{block}_{family}", 3)["z"]
                locations = pos + shift
                # If a shift leaves the block, use the same distance inward.
                edge = (locations < EDGE) | (locations >= NATIVE - EDGE)
                locations = np.where(edge, pos - shift, locations)
                assert np.all((locations >= EDGE) & (locations < NATIVE - EDGE))
                train = np.minimum(sub.z1.to_numpy(), sub.z2.to_numpy())
                score = np.minimum(z[locations], train[None, :]).max(axis=1)
                null = np.maximum(null, score)
        rows.append(
            {
                "limit_hz": limit,
                "observed": test,
                "draws": len(null),
                "median": np.median(null),
                "q95": np.quantile(null, 0.95),
                "q975": np.quantile(null, 0.975),
                "max_tail": (1 + sum(null >= test)) / (1 + len(null)),
            }
        )
    table = pd.DataFrame(rows)
    table.to_csv(ROOT / "local_null.csv", index=False, float_format="%.9f")
    print(table.round(4).to_string(index=False))
    atlas = hits()[::2]
    selected = []
    for r in df.nlargest(10, "minimum").itertuples():
        for j, t in enumerate(atlas):
            expected = r.mid1_hz + r.factor * (F[j] - F[0])
            hit = t.iloc[np.argmin(abs(t.mid.to_numpy() - expected))]
            selected.append(
                {
                    "block": r.block,
                    "model": r.model,
                    "training_rank": r.rank,
                    "minimum": r.minimum,
                    "visit": j + 1,
                    "expected_hz": expected,
                    "hit_row": int(hit.row),
                    "delta_hz": hit.mid - expected,
                    "hit_rate": hit.drift,
                    "hit_snr": hit.snr,
                }
            )
    pd.DataFrame(selected).to_csv(
        ROOT / "nearest_free.csv", index=False, float_format="%.8f"
    )


if __name__ == "__main__":
    main()
