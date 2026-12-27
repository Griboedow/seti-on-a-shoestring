"""Reconcile the same excluded stars in Parquet and DataLink before combining batches."""

import sys

import numpy as np
import pandas as pd
from archive import ROOT, chunks, convert, filename, read, write
from astropy.io import fits
from astropy.table import Table

AREA = ROOT.parent / "sky" / "scratch"
KEY = ["source_id", "transit_id"]


def bulk_paths():
    return sorted(AREA.glob("part*.side.gz"))


def bulk_records():
    d = pd.concat([q for p in bulk_paths() if not (q := pd.read_csv(p)).empty], ignore_index=True)
    assert not d.duplicated(KEY).any()
    return d.sort_values(KEY)


def stage():
    """Cache real epoch rows in a local FITS table marked BULK for later batches."""
    d = bulk_records()
    s = read("sample.csv.gz")
    print("Excluded stars available", d.source_id.nunique())
    batches = read("batches.csv")
    datalink = set(batches.loc[batches.source == "DataLink", "batch"])
    for _, g, ids in chunks(s):
        p = filename(ids)
        if p.exists() or p.stem in datalink:
            continue
        part = d.loc[d.source_id.isin(ids)]
        if part.source_id.nunique() != len(ids):
            continue
        h = fits.BinTableHDU(Table.from_pandas(part), name="BULK")
        h.header["ORIGIN"] = "Local conversion from ESA Gaia DR4 Parquet"
        h.writeto(p)
        print("Stored", p.name, len(part))


def check():
    d = bulk_records()
    s = read("sample.csv.gz")
    stats = []
    for cell, g, ids in chunks(s):
        p = filename(ids)
        if not p.exists() or fits.getheader(p, 1).get("EXTNAME") == "BULK":
            continue
        a = convert(p)
        t = d[d.source_id.isin(a.source_id)]
        if t.empty:
            continue
        x = a[a.source_id.isin(t.source_id)].set_index(KEY).sort_index()
        y = t.set_index(KEY).sort_index()
        assert x.index.equals(y.index)
        for k in x:
            if k == "g_obs_time":
                np.testing.assert_allclose(x[k], y[k], atol=2e-10, rtol=0, equal_nan=True)
            elif k.endswith("_flux"):
                np.testing.assert_array_equal(x[k].to_numpy(dtype="f4"), y[k].to_numpy(dtype="f4"))
            else:
                np.testing.assert_array_equal(x[k], y[k])
        stats.append(
            {
                "cell": cell,
                "group": g,
                "batch": p.stem,
                "stars": t.source_id.nunique(),
                "visits": len(x),
                "max_seconds": 86400 * (x.g_obs_time - y.g_obs_time).abs().max(),
            }
        )
    return pd.DataFrame(stats)


if __name__ == "__main__":
    if "--stage" in sys.argv:
        stage()
    if "--verify" in sys.argv:
        x = check()
        print("Matches", x.stars.sum(), x.visits.sum(), x.max_seconds.max())
        write(x, "overlap.csv")
