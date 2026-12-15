"""Secondary test of a two-way link with equal apparent brightness."""
import numpy as np
import pandas as pd

from geometry import LABELS, PAIRS
from orbit import NAME
from search import (prepare, get_weights, eligible, distribution, CLIP, SEED,
                    SEGMENTS, pvalue, support)
from sources import CACHE


def main():
    _, raw, mask, sigma, parts = prepare()
    y = np.clip(raw, -CLIP*sigma, CLIP*sigma)
    weights = get_weights()
    symmetric = weights[::2]+weights[1::2]
    assert np.max(symmetric) <= 1.
    good = eligible(symmetric, mask, parts)
    results = [distribution(symmetric, y, mask, pieces, SEED+70+h) for h, pieces in enumerate(parts)]
    first, last = results
    joint = np.minimum(first["z"], last["z"])
    null = np.minimum(first["null"], last["null"])
    maximum = null[:, good].max(axis=1)
    report = []
    for i, (a, b) in enumerate(PAIRS):
        rec = dict(pair=NAME[a]+"-"+NAME[b], eligible=good[i], weaker=joint[i],
                   p_both=pvalue(null[:, i], joint[i]),
                   p_max=pvalue(maximum, joint[i]) if good[i] else None)
        for key, dist, block in zip(SEGMENTS, results, parts):
            n, days = support(symmetric[i:i+1], mask, block)
            rec[key+"_days"] = days[0]
            rec[key+"_squared_cadences"] = n[0]
            rec[key+"_z"] = dist["z"][i]
        report.append(rec)
    df = pd.DataFrame(report).sort_values("weaker", ascending=False)
    df.to_csv("two_way.csv", index=False, float_format="%.9g")
    print(int(good.sum()), "eligible unordered pairs")
    print(df.query("eligible").head(3).round(4).to_string(index=False))
    one = [np.load(CACHE / (code + "_null.npz")) for code in SEGMENTS]
    obs = np.minimum(*[o["z"] for o in one])
    ref = np.minimum(*[o["null"] for o in one]).max(axis=1)
    results = pd.DataFrame(dict(direction=LABELS, weaker=obs,
                               p_max42=[pvalue(ref, z) for z in obs]))
    results.to_csv("all_directions.csv", index=False, float_format="%.9g")
    print(results.nlargest(2, "weaker").to_string(index=False))


if __name__ == "__main__":
    main()
