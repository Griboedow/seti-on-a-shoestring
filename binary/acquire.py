"""Public multi-epoch SPHEREx spectral images of the LHS 1817 binary."""
from pathlib import Path
import numpy as np,pandas as pd,requests,io,csv,hashlib,time,json
from astropy.io import fits
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://irsa.ipac.caltech.edu/SIA'
POS='91.37681,60.81721'
def plan():
    if (ROOT/'selection.csv').exists():return pd.read_csv(ROOT/'selection.csv')
    rows=[]
    for rel in ['dr1','qr3']:
        p=SCR/(rel+'.csv')
        if not p.exists():
            q=dict(COLLECTION='spherex_'+rel,POS='circle '+POS.replace(',',' ')+' 0.00002',RESPONSEFORMAT='CSV')
            r=requests.get(URL,params=q,timeout=(15,100))
            r.raise_for_status()
            p.write_bytes(r.content)
        for d in csv.DictReader(p.open(encoding='utf-8')):
            det=int(d['energy_bandpassname'][-1])
            if det<3:continue
            u=d['access_url']
            assert u.startswith('https://irsa.ipac.caltech.edu/ibe/data/spherex/')
            rows.append(dict(release=rel,det=det,mjd=float(d['t_min']),obs_id=d['obs_id'],url=u))
    df=pd.DataFrame(rows).drop_duplicates(['obs_id','det']).sort_values(['det','mjd'],ascending=[False,True]).reset_index(drop=True)
    df['key']=['obs%03d'%i for i in df.index]
    df.to_csv(ROOT/'selection.csv',index=False)
    return df
def file_for(r):return SCR/(r.key+'.fits')
def now():return datetime.now(timezone.utc).isoformat(timespec='seconds')
def main():
    s=requests.Session()
    q=plan()
    print(q.groupby(['det','release']).size(),flush=True)
    for rep in range(3):
        for r in q.itertuples():
            p=file_for(r)
            if p.exists():continue
            try:
                resp=s.get(r.url,params={'center':POS,'size':'.095'},timeout=(15,120))
                resp.raise_for_status()
                raw=resp.content
                assert len(raw)<8_000_000 and raw.startswith(b'SIMPLE')
                with fits.open(io.BytesIO(raw)) as f:
                    assert abs(f['IMAGE'].header['MJD-BEG']-r.mjd)<1.e-4
                    assert f['EPSF'].data['EPSF'].ndim==3 and f['IMAGE'].data.shape==f['FLAGS'].data.shape
                meta=dict(key=r.key,url=resp.url,sha256=hashlib.sha256(raw).hexdigest(),size=len(raw))
                p.with_suffix('.json').write_text(json.dumps(meta))
                p.with_suffix('.tmp').write_bytes(raw)
                p.with_suffix('.tmp').replace(p)
                print(now(),r.key,r.obs_id,len(raw),flush=True)
            except Exception as e:
                print(now(),r.key,'ERROR',type(e).__name__,str(e)[:110],flush=True)
                time.sleep(20)
                if isinstance(e,requests.HTTPError) and e.response.status_code in (403,429,503):time.sleep(120)
            time.sleep(5)
    meta=[json.loads(file_for(r).with_suffix('.json').read_text()) for r in q.itertuples() if file_for(r).exists()]
    pd.DataFrame(meta).to_csv(ROOT/'manifest.csv',index=False)
    print('Complete',len(meta),len(q),flush=True)
if __name__=='__main__':main()
