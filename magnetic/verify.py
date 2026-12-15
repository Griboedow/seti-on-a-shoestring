"""Check released tables against independent least-squares calculations."""
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT / f"{name}.csv", dtype={"source_id":str, "scan_id":str})


def validate():
    s = read("sample")
    d = read("comparison")
    assert s.source_id.is_unique and len(s) == 105 and len(d) == 108
    p = read("paired")
    c = p[~p.group.isin(["nearby", "target"])]
    assert len(c) == 30 and c.both.sum() == 3 and c.spectral.sum() == 0
    assert (c.holm_p < .05).sum() == 1
    assert c.loc[c.holm_p.idxmin(),"name"] == "AM Her"
    assert c.loc[c.frac_inject_detect >= .8,"name"].nunique() == 6
    v = pd.concat([read("scans_four"),read("scans_nearby")])
    v = v[v.run=="four"]
    assert v.offset.max() <= 1.5 and (v.e_mJy>0).all()
    assert not v.duplicated(["name","band","scan_id"]).any()
    assert (v[v.band==4].y_mJy<0).any()
    rel = []
    for row in p.itertuples():
        a = v[(v.name==row.name)&(v.season==row.season)]
        b = a[a.band==2].merge(a[a.band==3],on="scan_id",suffixes=("2","3"))
        t = .5*(b.bjd2.to_numpy()+b.bjd3.to_numpy())
        phi = (t-t.min()) * 2*np.pi / a.period.iloc[0]
        x = np.column_stack([np.ones(len(t)),np.cos(phi),np.sin(phi)])
        def solve(j):
            e, y = b[f"e_mJy{j}"].to_numpy(), b[f"y_mJy{j}"].to_numpy()
            beta = np.linalg.lstsq(x/e[:,None],y/e,rcond=None)[0]
            return beta[1]+1j*beta[2]
        q = solve(3)/solve(2)
        rel.append(abs(q - row.Habs*np.exp(2j*np.pi*row.lag))/abs(q))
    assert max(rel)<1e-5
    later = read("decline")
    assert len(later)==23 and later.name.iloc[0]=="LHS 1817"
    assert np.isclose(later.decline.iloc[0],7.00654, rtol=1e-4)
    forced = read("forced_pairs")
    assert not forced[forced.name!="LHS 1817"].spectral.eq(True).any()
    assert np.isclose(json.loads((ROOT/"physics.json").read_text())["energy"]["min_combined_W"],
                      4.7126e21,rtol=1e-4)
    print(f"Verified {len(p)} complex ratios. Maximum fractional difference {max(rel):.3g}.")
    for group, g in c.groupby("group"):
        print(group, len(g), int(g.both.sum()), round(g.frac_inject_detect.sum(),3),
              round(g.transfer_inject_match.sum(),3))
    batch = pd.concat([read("downloads_"+run) for run in ("four","three","neo","nearby")])
    print("WISE normalized rows and bytes", int(batch.rows.sum()), int(batch.bytes.sum()))


if __name__ == "__main__":
    validate()
