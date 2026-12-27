"""Barycentric time to TESS frame geometry, without reading validation images."""

import sys

import numpy as np
import pandas as pd
import requests
from archive import ROOT, SCR, read, write
from astropy.time import Time
from tess_stars2px import tess_stars2px_function_entry as project

sys.path.insert(0, str(ROOT.parents[1] / "footprints"))
from orbit import C, orbit

MIT = "https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv"


def intervals():
    if (ROOT / "sectors.csv").exists() and "--refresh" not in sys.argv:
        return
    local = SCR / "sector_times.csv"
    if not local.exists():
        r = requests.get(MIT, timeout=60)
        r.raise_for_status()
        local.write_bytes(r.content)
    t = pd.read_csv(local, comment="#")
    write(t[t.Sector.between(1, 19)], "sectors.csv")


def time_coverage(d, sectors=None):
    t = Time(2455197.5, d.g_obs_time.to_numpy(), scale="tcb", format="jd").tdb
    d = d.copy()
    d["bjd"] = t.jd1 - 2457000 + t.jd2
    dt = (t.jyear - d.ref_epoch) / 3.6e6
    d["ra_now"] = (d.ra + dt * d.pmra.fillna(0) / np.cos(np.radians(d.dec))) % 360.0
    d["dec_now"] = d.dec + dt * d.pmdec.fillna(0)
    a, b = np.radians(d[["ra_now", "dec_now"]].to_numpy().T)
    n = np.c_[np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)]
    trajectory = orbit()
    jd = d.bjd.to_numpy()
    t = jd.copy()
    for _ in range(3):
        t = jd - (trajectory(t) * n).sum(1) / C
    d["tdb"] = t
    times = read("sectors.csv") if sectors is None else sectors.copy()
    for key, field in [("start", "Start Time"), ("end", "End Time")]:
        times[key] = Time(times[field].to_list(), scale="utc", format="iso").tdb.jd - 2457000
    d["sector"] = 0
    d["camera"] = 0
    d["ccd"] = 0
    for k in ["column", "row", "edge"]:
        d[k] = np.nan
    for sec, g in times.groupby("Sector"):
        idx = np.logical_or.reduce(
            [d.tdb.between(r.start, r.end).to_numpy() for r in g.itertuples()]
        )
        q = d[idx]
        if q.empty:
            continue
        d.loc[idx, "sector"] = int(sec)
        ii, _, _, s, cam, ccd, x, y, _ = project(
            q.index.to_numpy(),
            q.ra_now.to_numpy(),
            q.dec_now.to_numpy(),
            trySector=int(sec),
            aberrate=False,
        )
        good = (ii >= 0) & (s == sec)
        edge = np.minimum.reduce([x - 44, 2093 - x, y, 2049 - y])
        for j in np.flatnonzero(good):
            i = ii[j]
            if d.at[i, "edge"] >= edge[j]:
                continue
            for key, vec in zip(["camera", "ccd", "column", "row", "edge"], [cam, ccd, x, y, edge]):
                d.at[i, key] = vec[j]
    d["proxy"] = d.g_loss * 10 ** (-0.4 * (d.phot_rp_mean_mag - 12))
    if "kind" not in d:
        d["kind"] = np.select(
            [d.test, d.dip, d.control], ["primary", "G only", "control"], default="rise"
        )
    d["on_chip"] = d.camera > 0
    return d


def rank(d):
    x = d[d.on_chip & ~d.rise].copy()
    x["tier"] = np.select([x.test, x.dip, x.dip_both], [0, 1, 2], default=3)
    return x.sort_values(["tier", "proxy", "source_id"], ascending=[True, False, True]).reset_index(
        drop=True
    )


def main():
    intervals()
    d = time_coverage(read("triggers.csv"))
    print(d.groupby("kind").agg(events=("source_id", "count"), on_chip=("on_chip", "sum")))
    write(
        d[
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
        "coverage.csv",
    )
    z = rank(d)
    print(z[["source_id", "kind", "g_loss", "bp_loss", "rp_loss", "sector", "edge"]].head())
    write(z, "ranked.csv")


if __name__ == "__main__":
    main()
