"""Reproduce the target list using only archive metadata and earlier target IDs."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SYNC = ROOT / "sync"
SCR = HERE / "scratch"


def catalogues():
    source = json.loads((HERE / "sources.json").read_text())
    for name, key in [("planets", "sha256"), ("pointings", "pointings_sha256")]:
        data = gzip.decompress((HERE / (name + ".csv.gz")).read_bytes())
        assert sha256(data).hexdigest() == source[key]
    q = pd.read_csv(HERE / "planets.csv.gz")
    q["TICID"] = q.tic_id.str.extract(r"(\d+)").astype("int64")
    assert q.pl_name.is_unique and q.groupby("TICID").hostname.nunique().max() == 1
    assert q.sy_dist.gt(0).all() and q.sy_dist.le(100).all()
    q = q[q.pl_controv_flag.eq(0)].copy()
    q["small"] = q.tran_flag.eq(1) & q.pl_rade.between(.5, 1.6)
    q["moderate"] = q.pl_insol.between(.25, 2.) & q.pl_rade.le(2.5)
    g = q.groupby("TICID").agg(host=("hostname", "first"), pc=("sy_dist", "min"),
                                count=("pl_name", "nunique"), small=("small", "any"),
                                moderate=("moderate", "any"), planets=("pl_name", "|".join))
    g["multiple"] = g["count"] >= 2
    prior = pd.read_csv(HERE.parent / "joint_optical/forecast.csv", usecols=["TICID"])
    assert prior.TICID.nunique() == 775
    g = g[(g.multiple | g.small | g.moderate) & ~g.index.isin(prior.TICID)]
    v = pd.read_csv(HERE / "pointings.csv.gz")
    assert not v.duplicated(["TICID", "sector"]).any()
    span = pd.read_csv(SYNC / "spans.csv")
    visits = v[v.Tmag <= 14].merge(span[span.use][["Sector", "mid"]],
                                   left_on="sector", right_on="Sector", validate="many_to_one")
    return g, visits.sort_values(["TICID", "sector"])


def selection():
    g, visits = catalogues()
    output = []
    for tic, v in visits[visits.TICID.isin(g.index)].groupby("TICID"):
        first, last = v.iloc[0], v.iloc[-1]
        gap = np.minimum(v.mid-first.mid, last.mid-v.mid)
        if gap.max() < 180.:
            continue
        h = g.loc[tic]
        reason = "|".join(k for k in ("multiple", "small", "moderate") if h[k])
        for stage, r in zip("ABC", [first, v.loc[gap.idxmax()], last], strict=True):
            output.append(dict(TICID=tic, sector=int(r.sector), stage=stage, Camera=int(r.Camera),
                               CCD=int(r.CCD), host=h.host, pc=h.pc, planets=h.planets, reason=reason,
                               Tmag=r.Tmag, mid_btjd=r.mid, listed=len(v)))
    result = pd.DataFrame(output)
    assert result.TICID.nunique() == 182 and result.host.nunique() == 182
    return result


def write():
    table = selection()
    table.to_csv(HERE / "selection.csv", index=False, lineterminator="\n")
    with (HERE / "patterns.csv").open("w", encoding="ascii", newline="") as file:
        file.write("sector,name\n")
        for s in sorted(table.sector.unique()):
            name = (SYNC / f"cache/pattern_{s}.txt").read_text().strip()
            assert f"-s{s:04d}-" in name and "{tic}" in name and name.endswith("-s_lc.fits")
            file.write(f"{s},{name}\n")


def check():
    res = selection()
    pd.testing.assert_frame_equal(res, pd.read_csv(HERE / "selection.csv"))
    assert res.groupby("TICID").mid_btjd.diff().dropna().min() >= 180
    one = res[res.stage == "A"]
    print(len(one), "distinct stars", one.planets.str.count(r"\|").sum()+len(one), "planets",
          {key: int(one.reason.str.contains(key).sum()) for key in ("multiple", "small", "moderate")})
    return res


if __name__ == "__main__":
    if sys.argv[1:] == ["write"]:
        write()
    elif sys.argv[1:]:
        raise SystemExit("Use select_hosts.py [write]")
    check()
