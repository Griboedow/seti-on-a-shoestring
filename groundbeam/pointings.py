"""Only pointing, exposure and source metadata. No ground photometry."""
from pathlib import Path
import sys,time,hashlib,requests,io
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'arrivals'))
import geometry as geo
geo.CACHE=SCR

def save(df,name):
    df.to_csv(ROOT/name,index=False,lineterminator='\n',float_format='%.16g')

def fetch(name,md5):
    url='https://zenodo.org/records/14179313/files/'+name
    other=ROOT.parent/'footprints/scratch'/name
    p=other if other.exists() else SCR/name
    if not p.exists():
        r=requests.get(url,timeout=(20,120))
        r.raise_for_status()
        assert hashlib.md5(r.content).hexdigest()==md5
        p.write_bytes(r.content)
    assert hashlib.md5(p.read_bytes()).hexdigest()==md5
    return pd.read_csv(p)

def stars():
    return fetch('Table2_flaring_star_catalog.csv','273e6fbb0a40a51aa00ec84d400ad61c')

def flares():
    return fetch('Table3_flare_catalog.csv','027115b261503f895f1cee94c0f4246c')

COLS='obsjd,expid,ccdid,qid,field,filtercode,exptime'
def run():
    f=flares()
    low=int(f.peak_time.min())+2456999
    high=int(f.peak_time.max())+2457002
    print(len(f),low,high)
    meta=[]
    for start in range(low,high,55):
        stop=min(high,start+55)
        path=f'tile_{start}.tbl'
        where=f'obsjd>={start} and obsjd<{stop} and ccdid=8 and qid=1 and infobits<33554432'
        for k in range(4):
            try:
                d=geo.irsa(path,COLS,where)
                break
            except (requests.RequestException,RuntimeError) as err:
                print(start,k,type(err).__name__,flush=True)
                if k==3: raise
                time.sleep(20*(k+1))
        assert d.expid.is_unique
        assert d.obsjd.ge(start).all() and d.obsjd.lt(stop).all() and len(d)<95000
        digest=hashlib.sha256((SCR/path).read_bytes()).hexdigest()
        meta.append(dict(start=start,stop=stop,rows=len(d),file=path,sha256=digest))
        print(time.strftime('%H:%M:%S',time.gmtime()),start,stop,len(d),flush=True)
    save(pd.DataFrame(meta),'tiles.tmp')
    (ROOT/'tiles.tmp').replace(ROOT/'tiles.csv')
if __name__=='__main__': run()
