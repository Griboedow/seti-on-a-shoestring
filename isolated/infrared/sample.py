"""Assemble the public two-minute schedules and match static Gaia dr3 positions."""

import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time

from common import LIST, SCR, TIMES, log, read, sha, upload, write


def fixed(path, url):
    f = SCR / path
    if not f.exists():
        time.sleep(1.5)
        r = requests.get(url, timeout=80)
        r.raise_for_status()
        f.write_bytes(r.content)
    return pd.read_csv(f, comment="#"), {"file": path, "url": url, "sha256": sha(f.read_bytes())}


def sources():
    times, tkey = fixed("tesstimes", TIMES)
    times = times[times.Sector.between(1, 81)].copy().rename(columns={"Sector": "sector"})
    for k, col in [("start", "Start Time"), ("end", "End Time")]:
        times[k] = Time(times[col].to_list(), format="iso", scale="utc").mjd
    write(times[["sector", "start", "end"]], "times.csv")
    records = [tkey]
    lists = []
    for sec in range(1, 82):
        t, info = fixed(f"s{sec:03d}.csv", LIST.format(sec))
        records.append(info)
        t.columns = t.columns.str.strip()
        assert t.TICID.is_unique
        q = t[t.Tmag.between(8.7, 13.7)].copy()
        q["sector"] = sec
        lists.append(q)
    write(pd.DataFrame(records), "schedules.csv")
    q = pd.concat(lists, ignore_index=True)
    coord = SkyCoord(q.RA.values, q.Dec.values, unit="deg").barycentrictrueecliptic
    q["lat"] = coord.lat.deg
    q["lon"] = coord.lon.deg
    z = q[abs(q.lat).between(80, 89.5)].copy()
    z["sectors"] = z.groupby("TICID").sector.transform("size")
    t = z[z.sectors >= 4].rename(
        columns={
            "TICID": "tic",
            "RA": "ra",
            "Dec": "dec",
            "Tmag": "tmag",
            "Camera": "camera",
            "CCD": "ccd",
        }
    )
    log("stars", z.TICID.nunique(), len(t), t.tic.nunique())
    write(t.sort_values(["tic", "sector"]), "assignments.csv.gz")
    return t.drop_duplicates("tic").sort_values(["lat", "lon", "tic"]).reset_index(drop=True)


def cones(t):
    q = """SELECT source_id,ra,dec,pmra,pmdec,parallax,parallax_over_error,bp_rp,
phot_g_mean_mag,phot_variable_flag,ruwe,TAP_UPLOAD.pos.idx_in FROM gaia_dr3_source
WHERE CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.0033333333333))=1"""
    blocks = [t.iloc[i : i + 720] for i in range(0, len(t), 720)]
    with ThreadPoolExecutor(2) as pool:
        result = list(pool.map(lambda block: upload(block, q, "tic", "gaia"), blocks))
    d = pd.concat([x for x, m in result], ignore_index=True).sort_values(["tic", "source_id"])
    write(d, "gaia.csv.gz")
    write(pd.DataFrame([m for x, m in result]), "gaia_queries.csv")


def selected():
    t = read("assignments.csv.gz").drop_duplicates("tic")
    x = read("gaia.csv.gz").merge(t, on="tic", suffixes=("", "_tic"), validate="m:1")
    x["off"] = 3600 * np.hypot((x.ra - x.ra_tic) * np.cos(np.radians(x.dec)), x.dec - x.dec_tic)
    y = x[x.off <= 1.2]
    y = y[~y.tic.duplicated(keep=False) & ~y.source_id.duplicated(keep=False)].copy()
    a = y[
        (np.hypot(y.pmra, y.pmdec) < 250)
        & (y.parallax_over_error >= 3)
        & (y.ruwe < 1.6)
        & (y.phot_variable_flag != "VARIABLE")
    ].copy()
    other = x.merge(
        a[["tic", "source_id", "ra", "dec", "phot_g_mean_mag"]], on="tic", suffixes=("", "_cen")
    )
    sep = 3600 * np.hypot(
        (other.ra - other.ra_cen) * np.cos(np.radians(other.dec_cen)), other.dec - other.dec_cen
    )
    close = other[
        (other.source_id != other.source_id_cen)
        & (sep <= 8)
        & (other.phot_g_mean_mag - other.phot_g_mean_mag_cen <= 3)
    ]
    a["near"] = a.tic.isin(close.tic)
    # Balance exposure count against saturation and raw data volume at the poles.
    a["score"] = a.sectors * np.exp(-0.4 * abs(a.tmag - 11.0))
    a = a.sort_values(["near", "score", "tic"], ascending=[True, False, True]).reset_index(
        drop=True
    )
    a.insert(0, "rank", np.arange(len(a)) + 1)
    a = a.drop(columns=["camera", "ccd", "sector"])
    log("unique", len(y), "eligible", len(a), "uncrowded", sum(~a.near))
    write(a, "stars.csv.gz")


if __name__ == "__main__":
    cones(sources())
    selected()
