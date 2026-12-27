"""Measure both fixed windows on the same exposures with an identical endpoint."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sky"))

from types import SimpleNamespace

import cutouts
import hours
import measure
import numpy as np
import pandas as pd
from download import SHIFTS
from positions import ROOT


def endpoint(result, edge):
    return (
        result["status"] == "usable"
        and edge >= 3
        and result["pass"]
        and result["offset"] <= 1
        and result["field_n"] >= 7
        and result["field_hits"] < 2
    )


def compare(m, r):
    c = r.bp_rp
    mag = r.phot_g_mean_mag - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473
    loss = 10 ** (0.4 * (20.44 - mag)) * r.g_loss
    target = SimpleNamespace(tdb=r.tdb, rate=loss)
    for shift in SHIFTS:
        t = r.tdb + shift
        idx = int(np.argmin(abs(m["t"] - t)))
        edge = 900 - 86400 * abs(m["t"][idx] - t)
        short = measure.analyze(cutouts.extract(m, t), t, loss)
        long, _ = hours.analyze(m, target, shift)
        for key, z in [("short", short), ("long", long)]:
            yield dict(
                source_id=r.source_id,
                sector=r.sector,
                shift=shift,
                window=key,
                rate=loss,
                nearest=m["index"][idx],
                edge=edge,
                hit=endpoint(z, edge),
                **z,
            )


def overview(d):
    records = []
    for sid, part in d.groupby("source_id", sort=False):
        a, b = [part[part.window == k].set_index("shift") for k in ("short", "long")]
        ok = (a.status == "usable") & (b.status == "usable") & (a.edge >= 3)
        off = ok[ok & (ok.index != 0)].index
        offlong = b.index[(b.status == "usable") & (b.edge >= 3) & (b.index != 0)]
        strict = (
            b.loc[0, "hit"]
            and b.loc[0, "image_pass"]
            and b.loc[0, "depth_pass"]
            and len(offlong) >= 5
            and not b.loc[offlong, "hit"].any()
        )
        records.append(
            {
                "source_id": sid,
                "paired": ok[0],
                "short": a.loc[0, "hit"],
                "long": b.loc[0, "hit"],
                "controls": len(off),
                "short_controls": a.loc[off, "hit"].sum(),
                "long_controls": b.loc[off, "hit"].sum(),
                "long_valid_controls": len(offlong),
                "all_long_hits": b.loc[offlong, "hit"].sum(),
                "strict": strict,
            }
        )
    return pd.DataFrame(records)


def run():
    data = []
    for r in pd.read_csv(ROOT / "ranked.csv").itertuples():
        with np.load(ROOT / f"s{r.sector}_{r.source_id}.npz", allow_pickle=False) as archive:
            m = dict(archive)
        m.update(x=m["x"].item(), y=m["y"].item(), url="")
        data.extend(compare(m, r))
    d = pd.DataFrame(data)
    summary = overview(d)
    d.to_csv(ROOT / "windows.csv", index=False, float_format="%.14g")
    summary.to_csv(ROOT / "comparison.csv", index=False)
    print(summary.to_string(index=False))
    print(summary[summary.paired].sum(numeric_only=True).drop("source_id"))


if __name__ == "__main__":
    run()
