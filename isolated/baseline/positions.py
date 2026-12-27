"""Reconstruct the complement of the original regional target list, before any pixels."""

import json
import sys
from hashlib import sha256
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
SKY = ROOT.parent / "sky"
sys.path.insert(0, str(SKY))
from crossmatch import retrieve, table


def positions():
    a = pd.read_csv(SKY / "coverage.csv")
    b = pd.read_csv(ROOT.parent / "january" / "coverage.csv")
    b = b[b["sample"] != "targeted"]
    d = pd.concat([a, b], ignore_index=True)
    d = d[d.on_chip & ~d.source_id.isin(pd.read_csv(SKY / "ranked.csv").source_id)]
    keys = [
        "source_id",
        "transit_id",
        "kind",
        "ra_now",
        "dec_now",
        "bjd",
        "tdb",
        "sector",
        "camera",
        "ccd",
        "edge",
    ]
    x = (
        d[keys]
        .merge(pd.read_csv(SKY / "events.csv.gz"), on=keys[:2], validate="1:1")
        .merge(pd.read_csv(SKY / "catalog.csv.gz"), on="source_id", validate="1:1")
    )
    assert len(x) == 16 and x.dip_both.all()
    return x.rename(columns={"loss": "g_loss"})


def run():
    x = positions()
    x.to_csv(ROOT / "ranked.csv", index=False)
    print(
        x[
            [
                "source_id",
                "sector",
                "kind",
                "phot_variable_best_class",
                "phot_variable_flag",
                "ruwe",
                "ipd_frac_multi_peak",
                "g_loss",
            ]
        ]
        .round(3)
        .to_string(index=False),
        flush=True,
    )
    if "--names" not in sys.argv:
        return
    rows = []
    for r in x.itertuples():
        tic, viz = retrieve(r, ROOT)
        a = json.loads(tic.read_bytes())["data"]
        s = viz.read_text()
        entry = table(s, "I_355_gaiadr3")
        row = next((k for k in entry if int(k["Source"]) == r.source_id), None)
        t = next((k for k in a if str(k["GAIA"]) == str(r.source_id)), {})
        vsx = table(s, "B_vsx_vsx")
        print(r.source_id, t.get("ID"), len(vsx), flush=True)
        rows.append(
            {
                "source_id": r.source_id,
                "tic": str(t.get("ID", "")),
                "twomass": t.get("TWOMASS"),
                "dr3": row["Source"] if row else None,
                "vsx_35": len(vsx),
                "vsx": "|".join(k.get("Name", "") for k in vsx),
                "tic_hash": sha256(tic.read_bytes()).hexdigest(),
                "vizier_hash": sha256(viz.read_bytes()).hexdigest(),
            }
        )
    pd.DataFrame(rows).to_csv(ROOT / "names.csv", index=False)


if __name__ == "__main__":
    run()
