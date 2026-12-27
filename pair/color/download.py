"""Refetch just the two NEOWISE bands from the published field query."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT/'floor'))
import retrieve as archive

CACHE = HERE/'scratch'
CACHE.mkdir(exist_ok=True)
archive.SCR = CACHE
FIELD = pd.read_csv(archive.ROOT/'controls.csv')


def acquire(task):
    band, first, key, n, digest = task
    query = ("SELECT ra,dec,mjd,scan_id,frame_num,cc_flags,moon_masked,qual_frame,sso_flg,"
             "w2mpro,w2sigmpro,w2sat,w2rchi2,TAP_UPLOAD.pos.idx_in FROM neowiser_p1bs_psd WHERE "
             "CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.0016666667))=1")
    if band == 1:
        query = query.replace("w2", "w1")
    x = FIELD[["star","ra","dec"]].copy()
    x.loc[-1] = [0,archive.R,archive.D]
    x = x.sort_values("star").reset_index(drop=True)
    x["star"] = x.star.astype(int)
    x.loc[0,"ra"] += 3.25*.290189/3600/np.cos(np.radians(archive.D))
    x.loc[0,"dec"] -= 3.25*.788782/3600
    x.columns = ["idx_in","ra_in","dec_in"]
    filename = key[:16]+".csv.gz"
    prior = PROJECT/'five/remnant/scratch'/filename
    if prior.exists() and not (CACHE/filename).exists():
        (CACHE/filename).write_bytes(prior.read_bytes())
    _, result = archive.tap(query, x.iloc[first:first+48])
    assert result["query"] == key and result["rows"] == n
    print(band, first, n, digest == result["sha256"], flush=True)
    return dict(band=band, first=first, **result)


if __name__ == "__main__":
    tasks = []
    for band, path in [(1,"losscolour"),(2,"floor")]:
        table = pd.read_csv(PROJECT/path/'files.csv')
        for j,r in enumerate(table[table.run == "neo"].itertuples()):
            tasks.append((band,48*j,r.query,r.rows,r.sha256))
    with ThreadPoolExecutor(3) as pool:
        result = list(pool.map(acquire, tasks))
    pd.DataFrame(result).to_csv(HERE/'inputs.csv',index=False)
