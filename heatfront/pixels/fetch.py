"""Acquire public TESS target pixels by substituting the corresponding product type."""
from pathlib import Path
import hashlib
import sys
import time

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

ROOT=Path(__file__).resolve().parent
PROJECT=ROOT.parents[1]
CACHE=ROOT/"scratch"
MANIFEST=ROOT/"archive.csv"


def url(sector):
    if sector==73:
        loc=pd.read_csv(PROJECT/"epoch/tess.csv").iloc[0].url
    else:
        archive=pd.read_csv(PROJECT/"phase/archive.csv")
        loc=archive[archive.name.str.contains(f"-s{sector:04d}-") &
                    archive.name.str.endswith("-s_lc.fits")].iloc[0].url
    return loc.replace("_lc.fits","_tp.fits")


def checksum(p,hdu):
    # TESS can include CHECKSUM but omit DATASUM. Astropy then assumes
    # a zero data sum. Check the actual big-endian header + data bytes.
    info=hdu.fileinfo()
    start=info["hdrLoc"]
    stop=info["datLoc"]+info["datSpan"]
    words=np.memmap(p,dtype=">u4",mode="r",offset=start,shape=((stop-start)//4,))
    total=int(words.sum(dtype="uint64"))
    while total>0xffffffff:
        total=(total>>32)+(total&0xffffffff)
    assert total==0xffffffff


def collect(sectors):
    rows=pd.read_csv(MANIFEST).set_index("sector").to_dict("index") if MANIFEST.exists() else {}
    CACHE.mkdir(exist_ok=True)
    for sector in sectors:
        loc=url(sector)
        p=CACHE/Path(loc).name
        if not p.exists():
            print("request",loc,flush=True)
            result=requests.get(loc,timeout=(15,120))
            if not result.ok:
                print(sector,result.status_code,flush=True)
                if result.status_code==404:
                    time.sleep(2)
                    continue
                return False
            p.write_bytes(result.content)
            time.sleep(2)
        with fits.open(p) as files:
            for hdu in files:
                if 'CHECKSUM' in hdu.header:
                    checksum(p,hdu)
            assert files[0].header["TICID"]==71038757 and files[0].header["SECTOR"]==sector
            assert files[1].data["FLUX"].ndim==3
        digest=hashlib.sha256(p.read_bytes()).hexdigest()
        if sector in rows:
            assert digest==rows[sector]["sha256"]
        rows[sector]=dict(bytes=p.stat().st_size,sha256=digest,url=loc)
        print(sector,p.stat().st_size,digest,flush=True)
        pd.DataFrame.from_dict(rows,orient="index").sort_index().to_csv(MANIFEST,index_label="sector")
    return True


if __name__=="__main__":
    expected=pd.read_csv(MANIFEST).sector.to_list() if MANIFEST.exists() else [19,20,59,60,73]
    if not collect(list(map(int,sys.argv[1:])) or expected):
        raise SystemExit(1)
