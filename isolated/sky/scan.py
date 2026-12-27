"""Screen ESA Gaia DR4 visit rows, then replay an equal fractional loss in each band."""

import gzip
import sys
import time
from hashlib import sha256

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from bulk import FIELDS, ROOT, SCR, files, get

ID = "source_id"
SEARCH = ROOT.parent / "gaia" / "sample.csv.gz"
F = ["g_flux", "bp_flux", "rp_flux"]
COLS = [
    ID,
    "transit_id",
    "g_obs_time",
    "g_n_obs",
    *F,
    "transit_acq_flags",
    "transit_proc_flags",
    *[f"af{i}" for i in range(1, 10)],
    "bp_flag",
    "rp_flag",
]


def write(d, path):
    data = d.to_csv(index=False, float_format="%.16g", lineterminator="\n").encode()
    path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)


def robust(y, codes):
    m = y.groupby(codes, sort=False).transform("median")
    delta = 1 - y / m
    s = delta.abs().groupby(codes, sort=False).transform("median")
    return m, delta, 1.4826 * s


def score(d):
    """Return one mask per epoch. Thresholds on unrounded fractions of the median."""
    code = d[ID]
    m, depth, s = robust(d.g_flux, code)
    clean = (s < 0.014826) & m.between(2500, 1800000)
    out = pd.DataFrame({"quiet": clean, "base": m, "loss": depth, "scatter": s})
    for k in ["bp", "rp"]:
        band = d[k + "_flux"].where(d[k + "_flux"] > 0)
        _bm, change, s0 = robust(band, code)
        out[k + "_n"] = band.groupby(code, sort=False).transform("count")
        out[k + "_loss"] = change
        out[k + "_scatter"] = s0
    for name, sign in [("dip", 1), ("rise", -1)]:
        hit = sign * depth >= np.maximum(0.10, 8 * s)
        keep = clean & hit & hit.groupby(code, sort=False).transform("sum").eq(1)
        out[name] = keep
        good = keep.copy()
        for k in ["bp", "rp"]:
            limit = np.maximum(np.maximum(0.04, 0.40 * sign * depth), 3 * out[k + "_scatter"])
            good &= out[k + "_n"].ge(15) & (sign * out[k + "_loss"] >= limit)
        out[name + "_both"] = good
    return out


def flags(tab, indices, transits):
    raw = tab["phot_ccd_proc_flags"].take(indices).combine_chunks()
    a = raw.flatten().to_numpy().reshape(len(indices), 12)
    z = pd.DataFrame(a[:, 1:10], columns=COLS[-11:-2])
    z["bp_flag"] = a[:, 10]
    z["rp_flag"] = a[:, 11]
    af = a[:, 1:10].copy()
    af[((transits >> 12) & 7) == 4, -1] = 0
    z["rejected"] = ((af & 128) > 0).sum(axis=1)
    z["extra"] = ((af & ~128) != 0).any(axis=1)
    return z


def trials(x, observed, seed):
    """One random visit per quiet star, preserving missing colors and existing anomalies."""
    q = x[observed.quiet].reset_index(drop=True)
    if q.empty:
        return {}
    rng = np.random.default_rng([5741, seed])
    starts, counts = np.unique(q.source_id, return_index=True, return_counts=True)[1:]
    chosen = starts + rng.integers(0, counts)
    result = {"trials": len(chosen)}
    for label, sign in [("zero", 0), ("drop", 0.20), ("gain", -0.20), ("deep", 0.50)]:
        z = q.copy()
        z.loc[chosen, F] = q.loc[chosen, F] * (1 - sign)
        a = score(z).iloc[chosen]
        for k in ["dip", "dip_both", "rise_both"]:
            result[label + "_" + k] = a[k].sum()
    return result


def reduce_file(index, region, p):
    tab = pq.read_table(p, columns=list(FIELDS), use_threads=False)
    sid = tab[ID].to_numpy()
    assert (np.diff(sid) >= 0).all()
    ids, starts, counts = np.unique(sid, return_index=True, return_counts=True)
    omit = pd.read_csv(SEARCH, usecols=[ID])[ID]
    excluded = np.isin(ids, omit)
    eligible = ~excluded
    eligible[[0, -1]] = False
    base = {
        "file": p.name,
        "region": region,
        "rows": len(sid),
        "first": ids[0],
        "last": ids[-1],
        "sources": len(ids),
        "boundary": 2,
        "excluded": excluded[1:-1].sum(),
        "interior": eligible.sum(),
    }
    gv = tab["g_flux"].to_numpy()
    good = (
        np.repeat(eligible, counts)
        & (tab["g_n_obs"].to_numpy() >= 7)
        & np.isfinite(gv)
        & (gv > 0)
        & np.isfinite(tab["g_obs_time"].to_numpy())
    )
    count = np.add.reduceat(good, starts)
    m = pd.Series(gv[good]).groupby(sid[good], sort=False).median()
    keep = m[m.between(2500, 1800000)].index
    base["sufficient"] = (count >= 25).sum()
    pick = (count >= 25) & np.isin(ids, keep)
    base["bright"] = pick.sum()
    indices = np.flatnonzero(good & np.repeat(pick, counts))
    data = {name: tab[name].to_numpy()[indices] for name in FIELDS[:-1]}
    x = pd.DataFrame(data)
    x[F] = x[F].astype(float)
    obs = score(x)
    base.update(
        quiet=x.loc[obs.quiet, ID].nunique(),
        visits=obs.quiet.sum(),
        dips=obs.dip.sum(),
        rises=obs.rise.sum(),
        dip_color=obs.dip_both.sum(),
        rise_color=obs.rise_both.sum(),
    )
    targets = x.loc[obs.dip_both | obs.rise_both, ID].unique()
    wanted = x[ID].isin(targets)
    s = x[wanted].reset_index(drop=True)
    tag = flags(tab, indices[wanted], s.transit_id.to_numpy())
    assert len(s) == len(tag)
    s = pd.concat([s, tag, obs[wanted].reset_index(drop=True)], axis=1)
    events = s.loc[s.dip_both | s.rise_both].copy()
    events["file"] = p.name
    base["clipped_dip"] = (events.dip_both & (events.rejected >= 7)).sum()
    base["clipped_rise"] = (events.rise_both & (events.rejected >= 7)).sum()
    base.update(trials(x, obs, index))
    return base, events, s[COLS]


def one(index, region, url, n, retain=False):
    prefix = SCR / f"part{index:03d}"
    if prefix.with_suffix(".csv").exists():
        return
    start = time.monotonic()
    from sidelist import extract

    p, log = get(url, n)
    extract(p, SCR / f"part{index:03d}.side.gz")
    info, events, visits = reduce_file(index, region, p)
    info["segments_sha256"] = sha256(log.encode()).hexdigest()
    info["url"] = url
    write(events, prefix.with_suffix(".events.gz"))
    write(visits, prefix.with_suffix(".visits.gz"))
    write(pd.DataFrame([info]), prefix.with_suffix(".csv"))
    print(
        time.strftime("%H:%M:%S", time.gmtime()),
        index,
        p.name,
        info["quiet"],
        info["dip_color"],
        info["clipped_dip"],
        info["rise_color"],
        round(time.monotonic() - start, 1),
        flush=True,
    )
    if not retain:
        p.unlink()


def combine():
    parts = sorted(SCR.glob("part???.csv"))
    result = pd.concat([pd.read_csv(x, dtype={"region": str}) for x in parts], ignore_index=True)
    assert result.file.is_unique
    z = result.sort_values("first")
    assert (z["last"].to_numpy()[:-1] <= z["first"].to_numpy()[1:]).all()
    events, visits = [
        pd.concat(
            [a for p in parts if not (a := pd.read_csv(p.with_suffix(t))).empty], ignore_index=True
        )
        for t in (".events.gz", ".visits.gz")
    ]
    assert (
        not events.duplicated([ID, "transit_id"]).any()
        and not visits.duplicated([ID, "transit_id"]).any()
    )
    assert events.groupby(ID).file.nunique().max() == 1
    print(result.drop(columns=["first", "last"]).sum(numeric_only=True))
    write(result, ROOT / "files.csv")
    write(events, ROOT / "events.csv.gz")
    write(visits, ROOT / "visits.csv.gz")


if __name__ == "__main__":
    if "--combine" not in sys.argv:
        for i, (reg, url, n) in enumerate(files()):
            one(i, reg, url, n)
    combine()
