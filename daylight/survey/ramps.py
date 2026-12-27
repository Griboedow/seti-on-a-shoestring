"""Measure ingress selection and leakage from shorter events on the 48 h grid."""

import numpy as np
import pandas as pd
from scan import HERE, SIGN, T0, grids, load, locations, profile, score


def run(stars, bins):
    rows = []
    hits = []
    for group, tic, crowd, scale, x in grids(stars, bins):
        i, s = locations(x, 8)
        passed, depth, *_ = score(x, scale, i, s, 8, edge=1)
        for sign, result in passed.items():
            for j in np.flatnonzero(result.all(1)):
                hits.append(
                    {
                        "group": group,
                        "tic": tic[i[j]],
                        "sign": sign,
                        "start": T0 + s[j] / 4,
                        "width": 2,
                        "sap_depth": depth[j, 0] * SIGN[sign],
                        "pdc_depth": depth[j, 1] * SIGN[sign],
                    }
                )
        for center in (24, 76):
            sel = s + 4 == center
            a, b = i[sel], s[sel]
            for offset in (0.0, 0.5):
                for w, amp in [(0, 0.0)] + [(k, v) for k in [4, 6, 8, 12] for v in [0.1, 0.2]]:
                    y = x
                    if w:
                        shape = profile(center + offset, w)
                        y = x * (
                            1
                            - amp
                            * shape[None, :, None]
                            * np.column_stack([crowd, np.ones(len(tic))])[:, None, :]
                        )
                    both = []
                    for edge in (0, 1):
                        z = score(y, scale, a, b, 8, edge=edge)[0]["fade"]
                        both.append(int(z.all(1).sum()))
                    rows.append(
                        {
                            "group": group,
                            "center": T0 + center / 4,
                            "offset_h": offset * 6,
                            "hours": w * 6,
                            "depth": amp,
                            "n": len(tic),
                            "usable": len(a),
                            "outer": both[0],
                            "inner": both[1],
                        }
                    )
    d = pd.DataFrame(
        hits, columns=["group", "tic", "sign", "start", "width", "sap_depth", "pdc_depth"]
    )
    d = d.sort_values(["sap_depth", "start"], ascending=[False, True]).drop_duplicates(
        ["tic", "sign"]
    )
    return {"ramps": pd.DataFrame(rows), "ramp_events": d.reset_index(drop=True)}


if __name__ == "__main__":
    for name, d in run(*load()).items():
        d.to_csv(HERE / f"{name}.csv", index=False)
        if name == "ramps":
            print(
                d[d.group == "primary"]
                .groupby(["hours", "depth"])[["n", "usable", "outer", "inner"]]
                .sum()
            )
        else:
            print(d.head(12).to_string(index=False))
