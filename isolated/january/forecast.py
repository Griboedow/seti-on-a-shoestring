"""Preserve original ranks and test the remaining partial TESS sector separately."""

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
GAIA = ROOT.parent / "gaia"
SKY = ROOT.parent / "sky"
sys.path.insert(0, str(GAIA))
from coverage import time_coverage


def main():
    sectors = pd.read_csv(ROOT / "sector.csv")
    cohort = pd.read_csv(GAIA / "triggers.csv")
    a = time_coverage(cohort, sectors)
    t = pd.read_csv(SKY / "events.csv.gz")
    t = (
        t[t.dip_both]
        .merge(pd.read_csv(SKY / "catalog.csv.gz"), on="source_id")
        .merge(pd.read_csv(SKY / "selection.csv"), on=["source_id", "transit_id"])
        .rename(columns={"loss": "g_loss"})
    )
    b = time_coverage(t, sectors)
    fields = [
        "source_id",
        "transit_id",
        "kind",
        "g_loss",
        "ra_now",
        "dec_now",
        "bjd",
        "tdb",
        "sector",
        "camera",
        "ccd",
        "edge",
        "on_chip",
    ]
    q = pd.concat(
        [
            a[fields].assign(sample="targeted", eligible=a.test),
            b[fields].assign(sample="region", eligible=b.suitable),
        ],
        ignore_index=True,
    )
    x = q[q.sector == 20]
    print(
        x[["sample", "source_id", "sector", "camera", "ccd", "on_chip", "eligible"]].to_string(
            index=False
        )
    )
    assert x[x.eligible].source_id.to_list() == [2258964167029150208]
    x.to_csv(ROOT / "coverage.csv", index=False, float_format="%.17g")
    d = a[a.on_chip & a.test]
    d.to_csv(ROOT / "ranked.csv", index=False, float_format="%.17g")
    print(
        d[["source_id", "transit_id", "sector", "tdb", "column", "row", "edge"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    main()
