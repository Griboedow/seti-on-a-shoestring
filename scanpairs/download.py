"""Fetch only the 40 fainter stars in the comparison set from ESA DataLink."""
from pathlib import Path
from datetime import datetime,timezone
from astropy.io import fits
import requests,time,zipfile,io,hashlib
import pandas as pd

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://gea.esac.esa.int/data-server/data'
P=['EPOCH_PHOTOMETRY','EPOCH_ASTROMETRY']
def cache(source,product):
    return SCR/f'{source}_{product}.fits'

def download(ids,product):
    ids=[k for k in ids if not cache(k,product).exists()]
    if not ids:return
    q=dict(VALID_DATA='false',ID=','.join(map(str,ids)),RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',
           FORMAT='fits',RETRIEVAL_TYPE=product,USE_ZIP_ALWAYS='true')
    for i in range(3):
        try:
            r=requests.get(URL,params=q,timeout=(20,180))
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as archive:
                for name in archive.namelist():
                    if not name.lower().endswith('.fits'):continue
                    buf=archive.read(name)
                    with fits.open(io.BytesIO(buf)) as f:
                        s=set(map(int,f[1].data['source_id']))
                        if not s: continue
                        assert len(s)==1 and s.issubset(ids)
                        assert ('g_flux' if product==P[0] else 'scan_pos_angle') in f[1].columns.names
                        k=next(iter(s))
                        path=cache(k,product)
                        tmp=path.with_suffix('.tmp')
                        tmp.write_bytes(buf)
                        tmp.replace(path)
            break
        except (requests.RequestException,zipfile.BadZipFile) as exc:
            print('retry',i+1,product,len(ids),type(exc).__name__)
            time.sleep(20*(1+i))
    missing=[k for k in ids if not cache(k,product).exists()]
    print(datetime.now(timezone.utc).isoformat(timespec='seconds'),product,'requested',len(ids),'missing',len(missing),
          'cached',len(list(SCR.glob('*.fits'))))
    time.sleep(3)
    if len(ids)>1 and missing:
        m=max(1,len(missing)//2)
        for start in range(0,len(missing),m):download(missing[start:start+m],product)

def main():
    q=pd.read_csv(ROOT/'systems.csv')
    ids=q.dr42.to_list()
    assert len(set(ids))==40
    # DataLink can return a combined table in response to multiple identifiers.
    # Keep one identifier per request to preserve the original FITS unmodified.
    for k in ids:
        for product in P:download([k],product)
    out=[]
    for k in ids:
        for product in P:
            p=cache(k,product)
            out.append(dict(source=k,product=product,bytes=p.stat().st_size if p.exists() else 0,
                        sha256=hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else ''))
    pd.DataFrame(out).to_csv(ROOT/'inputs.csv',index=False)
if __name__=='__main__':main()
