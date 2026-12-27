"""Public catalog context for every forecast, separate from the selection criteria."""

import gzip
import re
import sys
import time

import numpy as np
import pandas as pd
import requests

from common import DTYPE, SCR, TAP, log, read, sha, upload, write

# The cone radius covers all allowed proper motions comfortably.
SETS = {
    "allwise_p3as_psd": (2010.5, "designation,ra,dec,w1mpro,w2mpro,cc_flags,ph_qual,var_flg,nb"),
    "varwisepure": (2019.0, "cluster_id,designation,ra,dec,vartype,variability_snr,period1"),
    "varwiseext": (2019.0, "cluster_id,designation,ra,dec,vartype,variability_snr,period1"),
}
COLUMNS = [
    "tic",
    "catalog",
    "designation",
    "ra",
    "dec",
    "arcsec",
    "cluster_id",
    "vartype",
    "variability_snr",
    "period1",
    "w1mpro",
    "w2mpro",
    "cc_flags",
    "ph_qual",
    "var_flg",
    "nb",
]
FRAME = [
    "scan_id",
    "frame_num",
    "mjd",
    "qual_frame",
    "qi_fact",
    "qc_fact",
    "qn_fact",
    "qual_scan",
    "rbovera",
    "noisepix",
    "moon_sep",
    "saa_sep",
    "ntable",
    "nrchi_15",
]


def catalogs():
    stars = read("stars.csv.gz")
    alerts = read("forecast.csv")
    z = stars[stars.tic.isin(alerts.tic)]
    notes = []
    groups = []
    for table, (epoch, fields) in SETS.items():
        q = z.copy()
        q["ra"] += (epoch - 2016) * q.pmra / (3.6e6 * np.cos(np.radians(q.dec)))
        q["dec"] += (epoch - 2016) * q.pmdec / 3.6e6
        sql = (
            f"SELECT {fields},TAP_UPLOAD.pos.idx_in FROM {table} WHERE "
            "CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.002777777778))=1"
        )
        try:
            d, m = upload(q, sql, "tic", table)
        except (requests.RequestException, ValueError) as e:
            log("missing catalog", table, str(e)[:165])
            notes.append({"stage": table, "inputs": len(q), "status": "failed"})
            continue
        notes.append(dict(status="ok", **m))
        if not len(d):
            continue
        g = d.merge(q[["tic", "ra", "dec"]], on="tic", suffixes=("", "_ref"), validate="m:1")
        delta = (g.ra - g.ra_ref) * np.cos(np.radians(g.dec_ref))
        g["arcsec"] = 3600 * np.hypot(delta, g.dec - g.dec_ref)
        g["catalog"] = table
        groups.extend(g.to_dict("records"))
    d = pd.DataFrame(groups, columns=COLUMNS)
    d = d.sort_values(["tic", "catalog", "arcsec"])
    write(d, "nearby.csv")
    write(pd.DataFrame(notes), "context_queries.csv")


def exposure_meta():
    d = read("forecast.csv")
    ids = d["scan_id"].drop_duplicates().to_list()
    assert all(re.fullmatch(r"[0-9]{5}[a-z]", k) for k in ids)
    names = ",".join(f"'{k}'" for k in ids)
    sql = f"SELECT {','.join(FRAME)} FROM neowiser_p1bs_frm WHERE scan_id IN ({names})"
    f = SCR / ("frames_" + sha(sql.encode())[:12] + ".csv.gz")
    if not f.exists():
        for delay in [3.0, 25.0, 60.0]:
            time.sleep(delay)
            try:
                r = requests.post(
                    TAP,
                    data={
                        "REQUEST": "doQuery",
                        "LANG": "ADQL",
                        "QUERY": sql,
                        "FORMAT": "csv",
                        "MAXREC": 200000,
                    },
                    timeout=(12, 125),
                )
                if r.status_code in (429, 503):
                    time.sleep(75)
                r.raise_for_status()
                if b"scan_id" not in r.content[:1500]:
                    raise ValueError(r.text[:125])
                f.write_bytes(gzip.compress(r.content, mtime=0))
                break
            except (requests.RequestException, ValueError) as e:
                log("frame lookup", str(e)[:165])
    if f.exists():
        q = pd.read_csv(f, dtype=DTYPE)
        assert len(q) < 200000 and q.scan_id.isin(ids).all()
        assert not q.duplicated(["scan_id", "frame_num"]).any()
        # A local engineering comparison, independent of both light curves.
        center = d[["tic", "scan_id", "frame_num"]].rename(columns={"frame_num": "trigger"})
        q = q.merge(center, on="scan_id")
        nearby = q.loc[(q.frame_num - q.trigger).abs().between(1, 20), FRAME + ["tic"]]
        q = q.loc[q.frame_num == q.trigger, FRAME + ["tic"]]
        log("matched frame metadata", len(q), "of", len(d))
    else:
        q = pd.DataFrame(columns=FRAME + ["tic"])
        nearby = q.copy()
    write(q.sort_values("tic"), "exposures.csv")
    write(nearby.sort_values(["tic", "frame_num"]), "adjacent.csv")


if __name__ == "__main__":
    if "--frames" not in sys.argv:
        catalogs()
    if "--catalogs" not in sys.argv:
        exposure_meta()
