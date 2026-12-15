"""Use identical Gaia selections in smaller source-ID ranges when TAP times out."""
import hashlib
import io
import time
import json
import requests
import pandas as pd
from astrometry import SCR, URL, SESSION, ASTRO, sector
from geometry import construct

def cache(query,tag,cap=50000):
    query=' '.join(query.split())
    key=hashlib.sha256(query.encode()).hexdigest()[:14]
    final=SCR/(tag+'.parquet')
    meta=SCR/(tag+'.json')
    if final.exists() and meta.exists() and json.loads(meta.read_text())['key']==key:
        return pd.read_parquet(final)
    for trial in range(4):
        time.sleep(2+15*trial)
        try:
            t=time.perf_counter()
            cfg=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv', MAXREC=cap,QUERY=query)
            if len(query)<1200:
                response=SESSION.get(URL+'sync',params=cfg,timeout=(20,180))
            else:
                response=SESSION.post(URL+'sync',data=cfg,timeout=(20,180))
            print(tag,response.status_code,len(response.content),round(time.perf_counter()-t,1),flush=True)
            if response.status_code in (408,413,414,504):return None
            if response.status_code in (400,403,404):
                raise ValueError(response.text[:350])
            response.raise_for_status()
            raw=response.content
            if b'<VOTABLE' in raw[:500]: raise ValueError(raw[:350])
            df=pd.read_csv(io.BytesIO(raw),dtype={'source_id':'int64','dr3_source_id':'Int64',
                        'cc_flags':'string','ph_qual':'string','designation':'string'})
            if len(df)>=cap:return None
            if 'source_id' not in df:raise ValueError(df.columns)
            print(tag,'rows',len(df),flush=True)
            df.to_parquet(final,index=False)
            meta.write_text(json.dumps(dict(key=key,query=query,rows=len(df),bytes=len(raw),
                 sha256=hashlib.sha256(raw).hexdigest()),indent=2))
            return df
        except requests.RequestException as exc:
            print('retry',tag,type(exc).__name__,flush=True)
            if trial==3:raise

def fetch(cell,lo,hi,tag,first=False,depth=0):
    assert depth<=8
    query=ASTRO+f' AND g.source_id BETWEEN {lo} AND {hi-1}'
    if depth==0:assert query==sector(ASTRO,cell)
    # A cached split is reused even when the archive later runs faster.
    split=SCR/(tag+'.split')
    if not first and not split.exists():
        r=cache(query,tag)
        if r is not None:
            assert r.source_id.is_unique and r.source_id.between(lo,hi-1).all()
            return r
    split.touch()
    m=(lo+hi)//2
    return pd.concat([fetch(cell,lo,m,tag+'a',depth=depth+1),
                      fetch(cell,m,hi,tag+'b',depth=depth+1)],ignore_index=True)

# These nested NSIDE=8 Gaia tiles cover the full |b|>15 degree cut
# with more than a degree of guard at the dense Galactic equator.
def assemble():
    rows=[]
    for k in range(12):
        if k==7:
            # First half of the very crowded face, where the parent TAP query timed out.
            for lo,hi in [(452,454),(458,460),(462,466),(467,472)]:
                rows.append(fetch(k,lo<<53,hi<<53,f'astro7_{lo}_{hi}',depth=1))
            rows.append(fetch(k,480<<53,512<<53,'astro07b',depth=1))
        elif k in (9,10):
            # Avoid the densest strips in the two other southern plane faces.
            ranges={9:[(576,588),(596,612),(616,640)],10:[(640,649),(655,661),(666,672),(674,704)]}
            for lo,hi in ranges[k]:
                rows.append(fetch(k,lo<<53,hi<<53,f'astro{k}_{lo}_{hi}',depth=1))
        else:
            rows.append(fetch(k,k<<59,(k+1)<<59,f'astro{k:02d}',first=(k==3)))
    df=pd.concat(rows,ignore_index=True).sort_values('source_id').reset_index(drop=True)
    assert df.source_id.is_unique
    return df

if __name__=='__main__':
    construct(assemble(),save=True)
