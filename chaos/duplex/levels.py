"""Post hoc test of threshold transfer at an already frozen clock."""
import json

import numpy as np

from traces import HERE, load
from joint import calibrate
from timing import T, fit, received, readings, judge


def limit(v, y):
    levels = np.r_[-np.inf, np.unique(v), np.inf]
    mistakes = ((v[:, None] >= levels) != y[:, None]).sum(axis=0)
    width = max(0., v[y == 1].min() - v[y == 0].max())
    return dict(minimum=int(mistakes.min()), perfect_interval_v=width)


def analysis(data):
    y, _, _, _, cal, v = calibrate(data)
    c, _, train, _ = received(v)
    filt = np.column_stack([np.convolve(z, np.ones(5) / 5, "same") for z in v.T])
    f, p, _ = fit(np.concatenate(train))
    leader = int(np.argmax([fit(x)[2] for x in train]))
    step = (c[leader, 1] - c[leader, 0]) * .1
    change = np.where(np.arange(2) == leader, 0, step)
    same = np.full(2, c[leader].mean())
    result = {"leader": leader}
    for key, thresholds in [
        ("original", c.mean(axis=1)), ("transfer", same), ("minus", same - change),
        ("plus", same + change),
        ("trained", cal["low"] + .5 * np.diag(cal["contrast"])),
    ]:
        reader = filt >= thresholds
        matrix = readings(f, p, y, reader)
        score, recall = judge(matrix)
        sweep = [judge(readings(f, (p + k/64) % 1, y, reader))[0] for k in range(64)]
        result[key] = dict(threshold=thresholds.tolist(), joint=matrix, agreement=score,
                           recall=recall, equal=sum(s == score for s in sweep),
                           better=sum(s > score for s in sweep),
                           within_target=sum(s >= .95 for s in sweep))
    t = (np.arange(-1, int(f)+1) + p + .5) / f
    idx = np.array([np.argmin(np.abs(T - x)) for x in t if T[712] <= x <= T[1747]])
    result["oracle"] = [limit(a, b) for a, b in zip(filt[idx].T, y[idx].T)]
    return result


if __name__ == "__main__":
    d = analysis(load())
    (HERE / "levels.json").write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")
    for k, s in d.items():
        print(k, s)
