"""Common-mode and leave-one-scan checks for simultaneous W2 and W3 signals."""

import numpy as np
import pandas as pd

from colour import basis, ceiling
from observe import angle, save
from retrieve import PARENT


def estimate(label, data, mode):
    a = angle(data.bjd.to_numpy())
    X = np.column_stack([np.ones(len(a)), np.cos(a), np.sin(a)])
    y = data[[2, 3]].to_numpy()
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    ratio = c[1] / c[0]
    out = {
        "source": label,
        "mode": mode,
        "scans": len(a),
        "a2": ratio[0],
        "a3": ratio[1],
        "difference": ratio[1] - ratio[0],
    }
    if label == "LHS1817":
        out["cap3"] = ceiling(*basis(a), ratio[0])[0]
        out["gap"] = ratio[1] - out["cap3"]
    return out


def main():
    d = pd.read_csv(PARENT / "phase/wise.csv").query(
        "quality and run=='four' and band in [2,3]"
    )
    a = (
        d.pivot(
            index=["source", "scan_id", "frame_num", "bjd"],
            columns="band",
            values="relative",
        )
        .dropna()
        .reset_index()
    )
    v = a.groupby(["source", "scan_id"])[["bjd", 2, 3]].mean().reset_index()
    target = v[v.source == "LHS1817"].set_index("scan_id")
    ref = v[v.source != "LHS1817"].copy()
    rows = [estimate("LHS1817", target, "unadjusted")]
    for name, q in ref.groupby("source"):
        s = q.set_index("scan_id")
        g = s.loc[s.index.intersection(target.index)]
        rows.append(estimate(name, g, "same_scans"))
    for scan in target.index:
        rows.append(estimate("LHS1817", target.drop(scan), "omit_" + scan))
    for group in [
        "all",
        "omit_ref1",
        "omit_ref2",
        "omit_ref3",
        "omit_ref4",
        "omit_ref5",
    ]:
        h = ref[ref.source != group.removeprefix("omit_")].copy()
        h[[2, 3]] = h[[2, 3]] / h.groupby("source")[[2, 3]].transform("median")
        level = h.groupby("scan_id")[[2, 3]].median().loc[target.index]
        assert level.notna().all().all()
        f = target.copy()
        f[[2, 3]] = f[[2, 3]] / level
        rows.append(estimate("LHS1817", f, "divide_by_" + group))
    df = pd.DataFrame(rows)
    print(df.round(5).to_string(index=False))
    save(df, "field.csv")


if __name__ == "__main__":
    main()
