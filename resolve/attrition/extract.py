"""Extract a native 5x5 mask at each field position, grouped by exposure."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import warnings
import sys
import time
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
import pandas as pd
from fetch import HERE, PREV, PROJECT, path, save

warnings.filterwarnings("ignore",category=FITSFixedWarning)


def extract(task):
    name, ids, coords, mjd = task
    p = path(name)
    m,h = fits.getdata(p,header=True,memmap=False)
    assert h["BAND"]==2 and h["SCAN"]==name[:6] and h["FRNUM"]==int(name[6:9])
    assert abs(h["MJD_OBS"]-mjd)<1e-7
    xy = WCS(h).all_world2pix(coords,0,quiet=True)
    out = []
    for i,(x,y) in zip(ids,xy):
        a,b = round(x),round(y)
        tile = m[b-2:b+3,a-2:a+3]
        if tile.shape!=(5,5):
            continue
        out.append(dict(row=i,x=x,y=y,tile=" ".join(map(str,tile.flat))))
    return name,sha256(p.read_bytes()).hexdigest(),out


if __name__=="__main__":
    from wings_util import coordinates
    frames = pd.read_csv(HERE/"frames.csv.gz")
    world = coordinates(frames)
    jobs = {name:(name,g.index.to_numpy(),world[g.index],g.mjd.iloc[0])
            for name,g in frames.groupby("name")}
    entries, digests = [],{}
    with ProcessPoolExecutor(3) as pool:
        while True:
            pending = "--stream" in sys.argv and not (HERE/"masks.csv.gz").exists()
            todo = [t for t in jobs if path(t).exists()]
            if todo:
                for name,checksum,rows in pool.map(extract,[jobs.pop(t) for t in todo],chunksize=12):
                    entries.extend(rows)
                    digests[name] = checksum
                print("Extracted",len(digests),flush=True)
            if not pending:
                break
            time.sleep(6)
    manifest = pd.read_csv(HERE/"masks.csv.gz").set_index("name")
    assert digests == manifest.sha256.to_dict()
    table = pd.DataFrame(entries).sort_values("row")
    print("Stamps",len(table),"of",len(frames))
    save(table,"tiles.csv.gz")
