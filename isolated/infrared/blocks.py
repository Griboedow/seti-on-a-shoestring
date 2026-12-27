"""One slower asynchronous IRSA job at a time for additional ranked blocks."""

import gzip
import sys
import time

import numpy as np
import pandas as pd
import requests
from fetch import FIELDS, cache, query

from common import DTYPE, SCR, TAP, log, read, sha


def job(lo, hi, deadline=float("inf")):
    q = read("stars.csv.gz")
    d = q[q["rank"].between(lo, hi)].copy().sort_values("source_id")
    names = []
    for s in d.itertuples():
        par = query(s)
        a, b = map(float, par["objstr"].split())
        names.append((s.tic, a, b, float(par["radius"])))
    t = pd.DataFrame(names, columns=["idx_in", "ra_in", "dec_in", "radius"])
    data = (
        t[["idx_in", "ra_in", "dec_in"]]
        .to_csv(index=False, float_format="%.9f", lineterminator="\n")
        .encode()
    )
    radius = (t.radius.max() + 0.02) / 3600
    sql = (
        f"SELECT {','.join(FIELDS)},TAP_UPLOAD.pos.idx_in FROM neowiser_p1bs_psd WHERE "
        f"CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,{radius:.10f}))=1"
    )
    key = sha(data + sql.encode())[:16]
    pointer = SCR / ("tap_" + key)
    output = SCR / ("tap_" + key + ".csv.gz")
    if not pointer.exists() and not output.exists():
        if time.time() >= deadline:
            return
        log("submitting", lo, hi, key)
        r = requests.post(
            TAP.replace("/sync", "/async"),
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "QUERY": sql,
                "FORMAT": "csv",
                "MAXREC": 500000,
                "PHASE": "RUN",
                "UPLOAD": "pos,param:table",
            },
            files={"table": ("pos.csv", data, "text/csv")},
            allow_redirects=False,
            timeout=60,
        )
        r.raise_for_status()
        url = r.headers["Location"].replace("http://", "https://")
        pointer.write_text(url)
    if not output.exists():
        url = pointer.read_text()
        for j in range(38):
            time.sleep(min(100.0, max(0.0, deadline - time.time() - 25.0)))
            if time.time() >= deadline - 5:
                return
            try:
                r = requests.get(url + "/phase", timeout=30)
                r.raise_for_status()
                state = r.text.strip().upper()
                log(state[:55])
                if time.time() >= deadline:
                    return
                if state == "COMPLETED":
                    r = requests.get(url + "/results/result", timeout=210)
                    r.raise_for_status()
                    if not r.content.startswith(b"ra,"):
                        raise ValueError(r.text[:125])
                    output.write_bytes(gzip.compress(r.content, compresslevel=2, mtime=0))
                    break
                if deadline - time.time() < 35:
                    return
                if state in ["ERROR", "ABORTED"]:
                    r = requests.get(url + "/error", timeout=30)
                    raise ValueError(r.text[:360])
            except requests.RequestException as e:
                log(str(e)[:90])
                time.sleep(120)
    assert output.exists()
    f = pd.read_csv(output, dtype=DTYPE)
    assert len(f) < 500000 and f.idx_in.isin(d.tic).all()
    z = f.merge(t, on="idx_in", validate="m:1")
    sep = 3600 * np.hypot((z.ra - z.ra_in) * np.cos(np.radians(z.dec_in)), z.dec - z.dec_in)
    z = z[sep <= z.radius]
    result = z.groupby("idx_in")
    for s in d.itertuples():
        g = result.get_group(s.tic) if s.tic in result.groups else z.iloc[:0]
        buf = g[FIELDS].to_csv(index=False, float_format="%.13g", lineterminator="\n").encode()
        cache(s).write_bytes(gzip.compress(buf, mtime=0, compresslevel=3))
    log("downloaded", lo, hi, len(f), len(z), len(result.groups))


if __name__ == "__main__":
    job(
        int(sys.argv[1]),
        int(sys.argv[2]),
        float(sys.argv[3]) if len(sys.argv) > 3 else float("inf"),
    )
