"""Fetch the selected two-minute light curves from the public TESS bucket.
The optional slow- and fast-cadence supplements reuse the extraction routine.
"""
import io,hashlib,sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np,pandas as pd
from astropy.io import fits
from targets import CACHE,session

COLS={"t":"TIME","n":"CADENCENO","q":"QUALITY","flux":"PDCSAP_FLUX","err":"PDCSAP_FLUX_ERR",
      "sap":"SAP_FLUX","bg":"SAP_BKG","cx":"MOM_CENTR1","cy":"MOM_CENTR2"}
def path(tic,sector,cadence=120):
    return CACHE/f"{int(tic)}_{int(sector)}_{int(cadence)}.npz"
def fetch(item):
    tic,sec,cad,url=item
    fname=path(tic,sec,cad)
    if not fname.exists():
        r=session().get(url,timeout=90)
        r.raise_for_status()
        with fits.open(io.BytesIO(r.content),memmap=False) as ff:
            a,b=ff[0].header,ff[1].header
            assert a["TICID"]==tic and a["SECTOR"]==sec and abs(b["TIMEDEL"]*86400.-cad)<.1
            assert b["BJDREFI"]==2457000 and b["BJDREFF"]==0.
            frame={k:ff[1].data[v].astype("i8" if k in ["n","q"] else "f8") for k,v in COLS.items()}
            assert np.all(np.diff(frame["n"])>0)
            meta=dict(archive_tic=tic,sector=sec,cadence=cad,camera=a["CAMERA"],ccd=a["CCD"],crowding=b["CROWDSAP"],flux_fraction=b["FLFRCSAP"],ra=a["RA_OBJ"],dec=a["DEC_OBJ"],
                      nrows=len(frame["t"]),good=int(((frame["q"]==0)&np.isfinite(frame["flux"])).sum()),
                      url=url,sha256=hashlib.sha256(r.content).hexdigest(),size=len(r.content))
            np.savez_compressed(fname,**frame,**meta)
    with np.load(fname) as obj:
        assert str(obj["url"])==url
        return {k:obj[k].item() for k in obj.files if k not in COLS}

def load(row,cad=120):
    with np.load(path(row.archive_tic,row.sector,cad)) as obj:
        return {k:obj[k] for k in COLS}

def acquire(products,cad=120,workers=3):
    key="url" if cad==120 else "fast_url"
    todo=[(r.archive_tic,r.sector,cad,getattr(r,key)) for r in products.itertuples() if pd.notna(getattr(r,key))]
    rows=[]
    with ThreadPoolExecutor(workers) as pool:
        for i,rec in enumerate(pool.map(fetch,todo),1):
            rows.append(rec)
            if i%10==0 or i==len(todo):print(i,"of",len(todo),"files",flush=True)
    return pd.DataFrame(rows)
if __name__=="__main__":
    products=pd.read_csv("products.csv")
    archive=acquire(products)
    archive.to_csv("manifest.csv",index=False)
    print(archive[["good","nrows","size"]].sum())
