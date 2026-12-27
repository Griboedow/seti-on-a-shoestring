"""Look up source properties only after selecting single events from the full region."""

import sys

import numpy as np
import pandas as pd
from bulk import ROOT
from scan import write

sys.path.insert(0, str(ROOT.parent / "gaia"))
from coverage import time_coverage


def join(d, c):
    x = d.merge(c, on="source_id", how="left", validate="m:1")
    cols = ["phot_g_n_outlier", "phot_bp_n_outlier", "phot_rp_n_outlier"]
    x["found"] = x[cols].notna().all(axis=1)
    x["count_pass"] = (
        x.found
        & (x.phot_g_n_outlier >= 7)
        & (x.phot_bp_n_outlier >= 1)
        & (x.phot_rp_n_outlier >= 1)
    )
    x["miss"] = x.found & ~x.count_pass
    x["in_range"] = x.phot_g_mean_mag.between(10, 14.5) & x.phot_g_n_obs.ge(200)
    x["clipped"] = x.rejected.ge(7)
    x["suitable"] = (
        x.phot_variable_flag.isin(["NON_VARIABLE", "POSSIBLE"])
        & x.phot_variable_best_class.isna()
        & x.ruwe.lt(1.4)
        & x.ipd_frac_multi_peak.le(2)
    )
    x["kind"] = np.select(
        [x.rise_both, ~x.clipped, x.miss, x.count_pass],
        ["rise", "comparison", "miss", "pass"],
        default="missing counts",
    )
    return x


def forecast(d, c):
    x = join(d, c)
    print(x.groupby("kind")[["found", "count_pass", "in_range", "suitable"]].agg(["size", "sum"]))
    w = x[x.dip_both & x.ra.notna()].rename(columns={"loss": "g_loss"}).reset_index(drop=True)
    positions = time_coverage(w)
    positions["kind"] = w.kind
    z = positions[positions.on_chip].copy()
    print(z.groupby("kind").suitable.agg(["size", "sum"]))
    z["tier"] = z.kind.map({"miss": 0, "pass": 1, "comparison": 2}).fillna(3)
    z = z.sort_values(["tier", "proxy", "source_id"], ascending=[True, False, True])
    return x, positions, z


def main():
    d = pd.read_csv(ROOT / "events.csv.gz")
    c = pd.read_csv(ROOT / "catalog.csv.gz")
    x, q, z = forecast(d, c)
    write(
        x[
            [
                "source_id",
                "transit_id",
                "kind",
                "found",
                "in_range",
                "clipped",
                "count_pass",
                "miss",
                "suitable",
            ]
        ],
        ROOT / "selection.csv",
    )
    write(
        q[
            [
                "source_id",
                "transit_id",
                "kind",
                "bjd",
                "ra_now",
                "dec_now",
                "tdb",
                "sector",
                "camera",
                "ccd",
                "column",
                "row",
                "edge",
                "proxy",
                "on_chip",
            ]
        ],
        ROOT / "coverage.csv",
    )
    write(z[z.suitable], ROOT / "ranked.csv")


if __name__ == "__main__":
    main()
