"""Rebuild the astrometric input catalog. No epoch flux requested."""

import gzip
import hashlib
import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
PARAMS = {
    "-source": "J/A+A/649/A6/table1c",
    "-out": "GaiaEDR3,RA_ICRS,DE_ICRS,Plx,pmRA,pmDE,Gmag",
    "-out.max": "unlimited",
    "Plx": ">=20",
    "DE_ICRS": ">=-30",
    "pmRA": "-50..50",
    "pmDE": "-50..50",
    "Gmag": "8..17",
}
TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
QUERY = """SELECT source_id,ra,dec,parallax,pmra,pmdec,ra_error,dec_error,parallax_error,pmra_error,pmdec_error,ruwe,duplicated_source,ipd_frac_multi_peak,visibility_periods_used,phot_g_mean_mag,phot_variable_flag,TAP_UPLOAD.pos.idx_in
FROM gaia_dr3_source
WHERE CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.006111111111111))=1"""


def sha(data):
    return hashlib.sha256(data).hexdigest()


def save(d, k):
    (ROOT / f"{k}.csv.gz").write_bytes(gzip.compress(d.to_csv(index=False).encode(), mtime=0))


def foreground():
    SCR.mkdir(exist_ok=True)
    src = SCR / "gcns.tsv"
    if not src.exists():
        r = requests.get(VIZ, params=PARAMS, timeout=90)
        r.raise_for_status()
        assert b"GaiaEDR3" in r.content and b"#INFO\tError" not in r.content
        src.write_bytes(r.content)
    lines = [s for s in src.read_text().splitlines() if s.split("\t")[0].strip().isdigit()]
    d = pd.read_csv(
        io.StringIO("\n".join(lines)),
        sep="\t",
        names=["source_id", "ra", "dec", "plx", "pmra", "pmdec", "g"],
    )
    d = d[
        (d.plx >= 20)
        & (d.dec >= -30)
        & d.g.between(8, 17)
        & (abs(d.pmra) < 50)
        & (abs(d.pmdec) < 50)
    ]
    d = (
        d.sort_values(["plx", "source_id"], ascending=[False, True])
        .head(2400)
        .reset_index(drop=True)
    )
    d["idx_in"] = np.arange(len(d))
    assert d.source_id.is_unique
    save(d, "foreground")
    return d, {
        "name": "gcns",
        "url": requests.Request("GET", VIZ, params=PARAMS).prepare().url,
        "selected": len(d),
        "sha256": sha(src.read_bytes()),
    }


def cone(d, start):
    data = (
        d[["idx_in", "ra", "dec"]]
        .rename(columns={"ra": "ra_in", "dec": "dec_in"})
        .to_csv(index=False)
        .encode()
    )
    key = sha(QUERY.encode() + data)
    file = SCR / (key + ".csv")
    if not file.exists():
        r = requests.post(
            TAP,
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "QUERY": QUERY,
                "FORMAT": "csv",
                "UPLOAD": "pos,param:table",
                "MAXREC": 80000,
            },
            files={"table": ("pos.csv", data, "text/csv")},
            timeout=(12, 140),
        )
        r.raise_for_status()
        if b"idx_in" not in r.content[:1500]:
            raise ValueError(r.text[:300])
        file.write_bytes(r.content)
    out = pd.read_csv(file)
    assert len(out) < 80000
    return out, {
        "name": str(start),
        "url": TAP,
        "selected": len(out),
        "request": key,
        "sha256": sha(file.read_bytes()),
    }


if __name__ == "__main__":
    d, m = foreground()
    print(m, flush=True)
    chunks = []
    records = [m]
    for start in range(0, len(d), 400):
        part = d.iloc[start : start + 400]
        for attempt in range(3):
            try:
                time.sleep(1 + attempt * 7)
                a, info = cone(part, start)
                chunks.append(a)
                records.append(info)
                print(start, len(a), flush=True)
                break
            except requests.RequestException as exc:
                print(str(exc)[:140], flush=True)
        else:
            records.append({"name": str(start), "url": TAP, "selected": 0, "status": "unavailable"})
    save(pd.concat(chunks).sort_values(["idx_in", "source_id"]), "field")
    (ROOT / "queries.json").write_text(json.dumps(records, indent=2) + "\n")
