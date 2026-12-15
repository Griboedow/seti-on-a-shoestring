"""Reconcile candidate headers with the public Breakthrough Listen file index."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json
import sys
import requests
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'ridges'))
from read_archive import read

def files(source):
    p=SCR/(source+'.json')
    if not p.exists():
        r=requests.get('https://seti.berkeley.edu/opendata/api/query-files',
                       params={'target':source},timeout=(12,60))
        r.raise_for_status()
        assert isinstance(r.json()['data'],list)
        p.write_bytes(r.content)
    return pd.DataFrame(json.loads(p.read_bytes())['data'])

def run():
    _,meta=read()
    names=meta.source.unique()
    with ThreadPoolExecutor(2) as ex:
        db=dict(zip(names,ex.map(files,names)))
    output=[]
    for r in meta.itertuples():
        q=db[r.source]
        t=q[(q.telescope=='GBT')&(q.target==r.source)&(abs(q.mjd-r.tstart)*86400<1.01)]
        fine=t[t.url.str.contains(r'gpuspec\.0000\.(?:h5|fil)$',regex=True)]
        if not len(fine):
            print('Missing',r.source,r.tstart,t.url.to_list())
        else:
            p=fine.sort_values('size',ascending=False).iloc[0]
            output.append(dict(candidate=r.candidate,scan=r.scan,source=r.source,mjd=p.mjd,
                seconds=(p.mjd-r.tstart)*86400,api_ra_deg=p.ra,api_dec_deg=p.decl,
                bytes=p['size'],url=p.url,md5=p.md5sum))
    result=pd.DataFrame(output)
    result.to_csv(ROOT/'archive_index.csv',index=False,float_format='%.15g')
    print('Matches',len(result),'distinct files',result.url.nunique())

if __name__=='__main__':
    run()
