"""Freeze exposure IDs, orbital phases and static AllWISE source selection."""

from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / "scratch"
TARGET = "J060529.81+604914.2"
QUERY = """SELECT designation,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,cc_flags,ext_flg,nb,var_flg
FROM allwise_p3as_psd
WHERE CONTAINS(POINT(ra,dec),CIRCLE(91.374225,60.820623,1.15))=1
AND (w1mpro < 14.5 OR w2mpro < 14.5)"""


def field():
    path = SCRATCH / "field.csv"
    SCRATCH.mkdir(exist_ok=True)
    if not path.exists():
        r = requests.get(
            "https://irsa.ipac.caltech.edu/TAP/sync",
            params={
                "QUERY": QUERY,
                "FORMAT": "csv",
                "LANG": "ADQL",
                "REQUEST": "doQuery",
                "MAXREC": 100000,
            },
            timeout=180,
        )
        r.raise_for_status()
        if not r.content.startswith(b"designation,"):
            raise ValueError(f"TAP response {r.text[:400]}")
        path.write_bytes(r.content)
    t = (
        pd.read_csv(path, dtype={"cc_flags": str, "var_flg": str})
        .sort_values("designation")
        .reset_index(drop=True)
    )
    assert 500 < len(t) < 100000 and t.designation.eq(TARGET).sum() == 1
    ra, dec = np.radians(t[["ra", "dec"]].to_numpy().T)
    xyz = np.column_stack(
        (np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec))
    )
    tree = cKDTree(xyz)
    near = tree.query_ball_tree(tree, np.radians(16 / 3600))
    t["dist"] = np.linalg.norm(xyz - xyz[t.designation.eq(TARGET)], axis=1) * 206264.806
    for b in (1, 2):
        m = t[f"w{b}mpro"].values.copy()
        m[~(t[f"w{b}sigmpro"] > 0)] = np.nan
        contamination = np.array(
            [
                sum(
                    10.0 ** (-0.4 * (m[j] - m[i]))
                    for j in js
                    if j != i and np.isfinite(m[j])
                )
                for i, js in enumerate(near)
            ]
        )
        valid = (
            t.cc_flags.str[b - 1].isin(["0", "h"])
            & (t.ext_flg == 0)
            & (contamination < 0.05)
            & t.designation.ne(TARGET)
        )
        t[f"near{b}"] = contamination
        t[f"cal{b}"] = valid & (m >= 9) & (m < 11.5)
        t[f"test{b}"] = valid & (m >= 7) & (m < 9)
    return t


def exposures():
    t = pd.read_csv(ROOT.parent / "phase" / "wise.csv")
    f = t[t.source.eq("LHS1817") & t.band.eq(1) & t.run.isin(["four", "three"])].copy()
    f = f.sort_values("mjd")[
        ["run", "scan_id", "frame_num", "mjd", "bjd", "phase", "phase_sigma"]
    ]
    assert len(f) == 28 and f.scan_id.nunique() == 27
    return f


if __name__ == "__main__":
    f = exposures()
    f.to_csv(
        ROOT / "frames.csv", index=False, float_format="%.14g", lineterminator="\n"
    )
    t = field()
    use = t.test1 | t.test2 | t.cal1 | t.cal2 | t.designation.eq(TARGET)
    t[use].to_csv(
        ROOT / "stars.csv", index=False, float_format="%.10g", lineterminator="\n"
    )
    print(len(t), t[["cal1", "cal2", "test1", "test2"]].sum())
    print(t.sort_values("dist").head(7).to_string(index=False))
    print(
        t.loc[(t.test1 | t.test2) & (t.dist < 1050)]
        .sort_values("dist")
        .to_string(index=False)
    )
