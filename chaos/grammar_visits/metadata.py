"""Gather public planetary and pointing metadata without requesting photometry."""
from hashlib import sha256
import gzip
import json
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCR = HERE / "scratch"
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
QUERY = """select pl_name,hostname,tic_id,ra,dec,sy_dist,sy_pnum,sy_tmag,pl_orbper,
pl_rade,pl_insol,pl_eqt,tran_flag,pl_controv_flag
from pscomppars where tic_id is not null and sy_dist > 0 and sy_dist <= 100
order by sy_dist,hostname,pl_name"""


def collect():
    SCR.mkdir(exist_ok=True)
    dest = SCR / "planets.csv"
    if not dest.exists():
        response = requests.get(TAP, params={"query": QUERY, "format": "csv"}, timeout=(15, 120))
        response.raise_for_status()
        if not response.content.startswith(b"pl_name,hostname,tic_id"):
            raise ValueError(response.text[:300])
        dest.write_bytes(response.content)
    q = pd.read_csv(dest)
    q["TICID"] = q.tic_id.str.extract(r"(\d+)").astype("int64")
    sec = []
    pinned = {v["name"]: v["sha256"] for v in json.loads((ROOT / "sync/source_hashes.json").read_text())}
    for s in range(1, 97):
        source = ROOT / f"sync/cache/sector_{s:03}.csv"
        assert sha256(source.read_bytes()).hexdigest() == pinned[source.name]
        a = pd.read_csv(source, comment="#")
        a = a.loc[a.TICID.isin(q.TICID), ["TICID", "Camera", "CCD", "Tmag", "RA", "Dec"]].copy()
        a["sector"] = s
        sec.append(a)
    d = pd.concat(sec, ignore_index=True)
    d.sort_values(["TICID", "sector"]).to_csv(SCR / "pointings.csv", index=False, lineterminator="\n")
    for name in ("planets.csv", "pointings.csv"):
        data = (SCR / name).read_bytes()
        (HERE / (name+".gz")).write_bytes(gzip.compress(data, mtime=0))
    archive = dict(url=TAP, query=QUERY, sha256=sha256(dest.read_bytes()).hexdigest(),
                   pointings_sha256=sha256((SCR / "pointings.csv").read_bytes()).hexdigest())
    (HERE / "sources.json").write_text(json.dumps(archive, indent=2)+"\n", encoding="utf-8")
    print(len(q), "planets", q.TICID.nunique(), "TICs", len(d), "visits")


if __name__ == "__main__":
    collect()
