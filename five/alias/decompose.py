"""Decompose the fixed validation prediction and test angular contamination."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def complement(d, order):
    cols = d[[f"d{i}" for i in range(7)]].to_numpy()
    a = np.arctan2(cols[:, 0], cols[:, 1])
    for h in range(2, order + 1):
        # Order three is already present as the visit average of CCD terms.
        if h != 3:
            cols = np.column_stack([cols, np.sin(h*a), np.cos(h*a)])
    u, s, _ = np.linalg.svd(cols, full_matrices=False)
    q = u[:, s > s[0]*1e-10]
    return np.eye(len(d)) - q @ q.T


def rule(d, x, ys):
    # Refit the nuisance terms on every omission. Each column of ys is a trial.
    p = complement(d, 7)
    a = p @ x
    scale = (a @ ys) / (a @ a)
    power = (a @ a) / (x @ x)
    positive = scale > .5
    keep = positive & (scale <= 1.5) & (power >= .2)
    for order in [5, 9]:
        b = complement(d, order) @ x
        keep &= 2*(b @ ys) > b @ b
    deletions = []
    for group in np.unique(d.group):
        use = (d.group != group).to_numpy()
        left = complement(d[use], 7) @ x[use]
        deletions.append((2*(left @ ys[use]) - left @ left))
    gains = np.stack(deletions)
    fraction = (gains > 0).mean(axis=0)
    return keep & (fraction >= .8), positive, gains


def main():
    data = pd.read_csv(HERE / "visits.csv")
    results, omitted, trials = [], [], []
    for code, d in data.groupby("code"):
        x, y = d.pred.to_numpy(), d.measured.to_numpy()
        gain = (2*y-x) @ x
        passed, _, delta = rule(d, x, y[:, None])
        for group, change in zip(np.unique(d.group), delta[:, 0]):
            omitted.append(dict(code=code, omitted=group, gain_mas2=change))
        for order in (1, 5, 7, 9):
            p = complement(d, order)
            a, b = p @ x, p @ y
            left = (2*b-a) @ a
            angle = (2*(y-b)-(x-a)) @ (x-a)
            np.testing.assert_allclose(left+angle, gain, atol=1e-10)
            results.append(dict(code=code, order=order, visits=len(d), dof=round(np.trace(p)),
                                original_gain=gain/(y@y), angular_gain=angle/(y@y),
                                unique_gain=left/(y@y), power=a@a/(x@x), scale=(b@a)/(a@a),
                                residual_gain=left/(b@b), order7_positive_deletions=int((delta>0).sum()),
                                groups=len(delta), full_rule_passes=bool(passed[0])))
        if code != "C48":
            continue
        p = complement(d, 7)
        err = p @ (y-x)
        angular = y-x-err
        np.testing.assert_allclose(p @ angular, 0, atol=1e-10)
        groups, idx = np.unique(d.group, return_inverse=True)
        signs = np.random.default_rng(4817).choice([-1., 1.], (len(groups), 2048))
        background = angular[:, None] + err[:, None] * signs[idx]
        for factor in (0., .5, 1., 2.):
            passed, pos, _ = rule(d, x, background + factor*x[:, None])
            trials.append(dict(factor=factor, trials=len(pos), positive=int(pos.sum()),
                               full=int(passed.sum())))
    for name, rows in [("gain", results), ("omissions", omitted), ("power", trials)]:
        table = pd.DataFrame(rows)
        table.to_csv(HERE / (name+".csv"), index=False, float_format="%.11g")
        if name != "omissions":
            print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
