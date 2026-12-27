"""Fixed-phase persistence across time halves and scan orientations."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
LABELS = ["early_even", "early_odd", "late_even", "late_odd"]


def cells(d, col):
    four = d.groupby(["star", "cell"])[col].agg(["mean", "size"])
    means = four["mean"].unstack()
    return means[four["size"].unstack().ge(3).all(axis=1)]


def assess(score, field):
    arr = np.asarray(score)
    # Strictly exceed at least 99 percent. A tie counts against the prediction.
    lower = np.searchsorted(np.sort(field), arr, side="left")
    return (arr > 0) & (len(field) >= 100) & (lower >= .99*len(field))


def main():
    data = pd.read_csv(HERE / "coefficients.csv.gz")
    data["cell"] = 2*(data.visit >= 12).astype(int) + data.visit % 2
    data["opposite"] = -data.cosine
    results, recoveries, deletions, rotations = [], [], [], []
    for order, d in data.groupby("order"):
        for col in ["cosine", "sine", "opposite"]:
            series = cells(d, col)
            scores = series.min(axis=1)
            target = scores.loc[0]
            field = scores.drop(0).to_numpy()
            results.append(dict(order=order, term=col, **dict(zip(LABELS, series.loc[0])),
                                minimum=target, controls=len(field), as_high=(field>=target).sum(),
                                passes=assess(target, field)))
            if col != "cosine":
                continue
            table = series.rename(columns=dict(enumerate(LABELS)))
            table.to_csv(HERE/f"cells_{order}.csv", float_format="%.11g")
            for amp in [0., .005, .01, .02, .057]:
                found = sum(assess(value+amp, np.delete(field, i)) for i, value in enumerate(field))
                recoveries.append(dict(order=order, added=amp, trials=len(field), passes=found))
            star = d[d.star == 0].copy()
            for index in star.index:
                sm = cells(star.drop(index), col)
                value = sm.loc[0].min() if 0 in sm.index else np.nan
                deletions.append(dict(order=order, omit=star.loc[index, "visit"],
                                      minimum=value, passes=assess(value, field)))
            # The design and measurement errors are fixed. Rotations preserve
            # each fitted fundamental amplitude and erase its preferred angle.
            angles = np.random.default_rng(1817).uniform(0, 2*np.pi, size=(4096,len(star)))
            draws = np.cos(angles)*np.hypot(star.cosine, star.sine).to_numpy()
            low = np.stack([draws[:, star.cell == j].mean(axis=1) for j in range(4)]).min(axis=0)
            for amp in [0., .01]:
                rotations.append(dict(order=order, added=amp, trials=len(low),
                                      passes=assess(low+amp, field).sum(),
                                      as_high=(low+amp>=target).sum()))
    assert np.abs(data.loc[data.order==2, "leakage"]).max() < 1e-12
    for name, rows in [("scores",results), ("recovery",recoveries),
                       ("omit",deletions), ("rotations",rotations)]:
        df = pd.DataFrame(rows)
        df.to_csv(HERE / (name+".csv"), index=False, float_format="%.11g")
        if name != "omit":
            print(df.round(6).to_string(index=False))
        else:
            print(df.groupby("order").minimum.agg(["min","max","count"]))


if __name__ == "__main__":
    main()
