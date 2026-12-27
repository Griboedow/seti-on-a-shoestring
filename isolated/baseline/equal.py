"""Re-estimate both levels with equal numbers of frames and simple sky subtraction."""

import numpy as np
import pandas as pd
from positions import ROOT


def compare(m, r, t, expected):
    dt = (m["t"] - t) * 24
    j = np.argmin(abs(dt))
    assert m["quality"][j] == 0 and abs(dt[j]) <= 0.25
    v, u = np.indices((21, 21))
    radius = np.hypot(u - m["x"], v - m["y"])
    w = radius <= 2
    field = (radius > 3) & (radius <= 9)
    valid = np.isfinite(m["flux"]) & np.isfinite(m["err"]) & (m["err"] > 0)
    usable = valid[:, radius <= 3].all(axis=1) & (m["quality"] == 0)
    out = {}
    for name in ("near", "far"):
        sides = []
        for direction in [-1, 1]:
            if name == "near":
                lag = (np.arange(len(dt)) - j) * direction
                ok = usable & (lag > 0) & (lag <= 6) & (abs(dt - dt[j]) <= 3.5)
                order = lag
            else:
                lag = dt * direction
                ok = usable & (lag >= 10) & (lag <= 20)
                order = abs(lag - 15)
            ids = np.flatnonzero(ok)
            if len(ids) < 4:
                return {}
            use = ids[np.argsort(order[ids], kind="stable")[:4]]
            f = []
            for k in use:
                diff = m["flux"][k].astype(float) - m["flux"][j]
                annulus = field & valid[j] & valid[k]
                assert annulus.sum() >= 100
                f.append(diff[w].sum() - w.sum() * np.median(diff[annulus]))
            sides.append(np.median(f) / expected)
            out[name + ("_before" if direction < 0 else "_after")] = sides[-1]
        out[name] = min(sides)
    out["gain"] = out["far"] - out["near"]
    out["recovered"] = out["gain"] >= 0.5
    return out


def recount():
    z = pd.read_csv(ROOT / "windows.csv")
    records = []
    for r in pd.read_csv(ROOT / "ranked.csv").itertuples():
        with np.load(ROOT / f"s{r.sector}_{r.source_id}.npz", allow_pickle=False) as archive:
            m = dict(archive)
        for shift, b in z[z.source_id == r.source_id].groupby("shift"):
            if (b.status == "usable").all() and (b.edge >= 3).all():
                expected = b.loc[b.window == "long", "expected"].item()
                ans = compare(m, r, r.tdb + shift, expected)
                records.append(
                    {"source_id": r.source_id, "shift": shift, "expected": expected, **ans}
                )
    return pd.DataFrame(records)


if __name__ == "__main__":
    d = recount()
    d.to_csv(ROOT / "equal.csv", index=False, float_format="%.14g")
    print(
        d.groupby(d["shift"] == 0).agg(
            {
                "gain": ["median", "size", "count"],
                "near": "median",
                "far": "median",
                "recovered": "sum",
            }
        )
    )
