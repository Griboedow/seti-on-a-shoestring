"""Recompute all shift scores independently with direct cell indexing."""

import numpy as np
import pandas as pd

from search import HERE, LABELS


def highpass(x):
    out = []
    for i in range(4, len(x) - 4):
        window = x[i - 4 : i + 5]
        out.append(
            x[i] - np.nanmean(window) if np.isfinite(window).sum() >= 5 else np.nan
        )
    return np.array(out)


def verify():
    with np.load(HERE / "profiles.npz") as f:
        profiles = f["profiles"]
    table = pd.read_csv(HERE / "scores.csv")
    for d, key in enumerate(LABELS):
        for window, suffix in enumerate(["", "_blank"]):
            a, b = profiles[d, window]
            for row in table.itertuples():
                cs = []
                for x, y in zip(a, b[::-1]):
                    rx = highpass(x)
                    ry = np.roll(highpass(y), -row.lag_s // 10)
                    keep = np.isfinite(rx) & np.isfinite(ry)
                    assert keep.sum() >= 20
                    cs.append(-np.corrcoef(rx[keep], ry[keep])[0, 1])
                assert abs(min(cs) - getattr(row, key + suffix)) < 1e-8
    fit = table[abs(table.lag_s) <= 40]
    assert fit.loc[fit.Feb_ASKAP.idxmax(), "lag_s"] == 40
    ref = table.loc[table.lag_s == 40, ["Mar_ASKAP", "Apr_ATCA"]].to_numpy().sum()
    assert (
        np.add.outer(table.Mar_ASKAP.to_numpy(), table.Apr_ATCA.to_numpy())
        >= ref - 1e-10
    ).sum() == 977
    trials = pd.read_csv(HERE / "injections.csv")
    assert list(trials.groupby(["pattern", "depth"]).passed.sum()) == [62, 64, 64, 0, 2]
    print(
        "Verified 264 pulse and comparison scores, the joint rank and recovery counts."
    )


if __name__ == "__main__":
    verify()
