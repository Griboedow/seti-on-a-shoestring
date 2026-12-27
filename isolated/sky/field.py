"""Look for common Gaia losses in the same detector row at nearly the same instant."""

import io
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from bulk import CDN, ROOT, SCR, block, get
from scan import write

ID = "source_id"
T = "transit_id"
COLUMNS = [ID, T, "g_flux", "g_n_obs"]
GAIA = ROOT.parent / "gaia"


def product(k):
    for frame in ("files.csv", "pieces.csv"):
        table = pd.read_csv((ROOT if frame == "files.csv" else GAIA) / frame)
        q = table.loc[(table["first"] <= k) & (k <= table["last"])]
        if len(q):
            url = q.url.iloc[0]
            line = next(
                l for l in (SCR / "sizes").read_text().splitlines() if CDN + l.split()[0][2:] == url
            )
            return url, int(line.split()[1])
    raise KeyError(k)


def group_for(url, n, sid):
    cache = SCR / ("field_" + Path(url).stem + ".dat")
    if not cache.exists():
        cache.write_bytes(block(url, n, n - 65536, n))
    meta = pq.read_metadata(io.BytesIO(cache.read_bytes()))

    def contains(j):
        c = meta.row_group(j).column(1)
        assert c.path_in_schema == ID
        return c.statistics.min <= sid <= c.statistics.max

    return [j for j in range(meta.num_row_groups) if contains(j)]


def differences(series, transit):
    a = series.to_numpy(dtype=np.int64)
    same = ((a >> 12) & 31) == ((transit >> 12) & 31)
    dt = ((a >> 17) - (transit >> 17)) * 0.0002048
    return np.where(same, dt, np.inf)


def subset(r, excluded):
    url, n = product(r.source_id)
    groups = group_for(url, n, r.source_id)
    parts = []
    hit = False
    for j in groups:
        p, _ = get(url, n, columns=COLUMNS, workers=1, groups=[j], prefix=f"field{j}_")
        v = pq.ParquetFile(p).read_row_group(j, columns=COLUMNS, use_threads=False).to_pandas()
        assert v[ID].is_monotonic_increasing
        if not ((v[ID] == r.source_id) & (v[T] == r.transit_id)).any():
            continue
        hit = True
        dt = differences(v[T], r.transit_id)
        use = v.g_n_obs.ge(7) & v.g_flux.gt(0) & np.isfinite(v.g_flux)
        near = np.unique(v.loc[use & (abs(dt) <= 60), ID])
        keep = np.setdiff1d(near, np.r_[excluded, v[ID].iloc[[0, -1]].to_numpy()])
        x = v.loc[use & v[ID].isin(keep)].copy()
        x["target"] = r.source_id
        x["group"] = j
        parts.append(x)
        print(r.source_id, Path(url).name, j, len(near), len(keep), flush=True)
        time.sleep(2)
    assert hit
    return pd.concat(parts, ignore_index=True)


def collect(folder):
    excluded = np.union1d(
        pd.read_csv(GAIA / "sample.csv.gz")[ID], pd.read_csv(ROOT / "events.csv.gz")[ID]
    )
    parts = []
    for r in pd.read_csv(folder / "ranked.csv").itertuples():
        p = SCR / f"field_{r.source_id}.csv.gz"
        if not p.exists():
            write(subset(r, excluded), p)
        parts.append(pd.read_csv(p))
    write(pd.concat(parts, ignore_index=True), folder / "references.csv.gz")


def identify(v, r):
    dt = differences(v[T], r.transit_id)
    f = v.g_flux
    base = f.groupby(v[ID]).transform("median")
    delta = 1 - f / base
    mad = delta.abs().groupby(v[ID]).transform("median")
    good = f.groupby(v[ID]).transform("size").ge(25) & base.between(2500, 1.8e6) & (mad < 0.01)
    x = v.assign(seconds=dt, loss=delta, scatter=1.4826 * mad)
    y = x.loc[good & (abs(dt) <= 60)]
    assert y[ID].is_unique
    return y


def summary(folder):
    v = pd.read_csv(folder / "references.csv.gz")
    rows = []
    stars = []
    for r in pd.read_csv(folder / "ranked.csv").itertuples():
        y = identify(v.loc[v.target.eq(r.source_id)], r)
        stars.append(y)
        for radius in (15, 60):
            q = y[y.seconds.abs() <= radius]
            cut = np.maximum(0.05, 5 * q.scatter)
            dip = (q.loss >= cut).sum()
            rise = (-q.loss >= cut).sum()
            median = q.loss.median()
            rows.append(
                {
                    "source_id": r.source_id,
                    "transit_id": r.transit_id,
                    "seconds": radius,
                    "n": len(q),
                    "median": median,
                    "dips": dip,
                    "rises": rise,
                    "underpowered": len(q) < 10,
                    "shared": dip >= 2 or (len(q) >= 10 and median > 0.01),
                    "bright": rise >= 2 or (len(q) >= 10 and median < -0.01),
                }
            )
    x = pd.DataFrame(rows)
    write(x, folder / "field.csv")
    write(pd.concat(stars, ignore_index=True), folder / "simultaneous.csv")
    print(
        x[["source_id", "seconds", "n", "median", "dips", "rises", "shared"]].to_string(index=False)
    )


if __name__ == "__main__":
    folder = (
        ROOT.parent / "january"
        if "--january" in sys.argv
        else (GAIA if "--targeted" in sys.argv else ROOT)
    )
    if "--fetch" in sys.argv:
        collect(folder)
    summary(folder)
