"""Verify and cache public NICER cleaned events, keeping validation files separate."""
from pathlib import Path
import pandas as pd,numpy as np,sys,json,time,io,gzip,hashlib,requests
from astropy.io import fits
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
BASE='https://heasarc.gsfc.nasa.gov/FTP/nicer/data/obs/'
S=requests.Session()
S.headers.update({'User-Agent':'SETI-on-a-Shoestring / stellar timing'})
def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
def verify():
    state=json.loads((ROOT/'lock.json').read_text())
    for name,value in state.items():assert sha(ROOT/name)==value,name

def paths(obs):
    p=SCR/'events'/f'{obs}.npz'
    p.parent.mkdir(exist_ok=True,parents=True)
    return p,p.with_suffix('.json')

def read(obs):
    p,meta=paths(obs)
    with np.load(p) as f:return {c:f[c] for c in f}

def times(hdu,col):
    return hdu.data[col].astype(float)+float(hdu.header.get('TIMEZERO',0.))

def extract(raw,r):
    data=gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw
    assert data.startswith(b'SIMPLE'),data[:60]
    with fits.open(io.BytesIO(data),memmap=False) as ff:
        x=ff['EVENTS']
        assert str(x.header['OBS_ID']).strip()==r.obsid and str(x.header['TELESCOP']).upper()=='NICER'
        assert x.header['TIMEUNIT']=='s' and x.header['TIMESYS']=='TT'
        g=ff['GTI']
        t=times(x,'TIME')
        lo,hi=times(g,'START'),times(g,'STOP')
        assert np.all(hi>=lo) and np.all(lo[1:]>=hi[:-1])
        det=x.data['DET_ID'].astype(int)
        pi=x.data['PI'].astype(int)
        ok=np.isfinite(t)&(pi>=35)&(pi<400)&(det>=0)&(det//10<7)&(det%10<8)
        if r.drop_mpu1:ok&=(det//10!=1)
        ix=np.searchsorted(lo,t,side='right')-1
        if len(hi):ok&=(ix>=0)&(t<hi[ix])
        else:ok[:]=False
        idx=np.flatnonzero(ok)
        idx=idx[np.argsort(t[idx],kind='stable')]
        a=dict(t=t[idx],pi=pi[idx].astype(np.int16),det=det[idx].astype(np.int8),gti=ix[idx].astype(np.int32),lo=lo,hi=hi)
        rec=dict(original=len(t),selected=len(idx),intervals=len(hi),seconds=float((hi-lo).sum()),
            soft=int((a['pi']<115).sum()),hard=int((a['pi']>=115).sum()),tzero=float(x.header.get('TIMEZERO',0.)),
            timeunit=x.header['TIMEUNIT'],mjdref=x.header['MJDREFI']+x.header['MJDREFF'])
    return a,rec

def fetch(r):
    p,q=paths(r.obsid)
    if p.exists() and q.exists():
        rec=json.loads(q.read_text())
        assert rec['source']==r.source and rec['split']==r.split and rec['obsid']==r.obsid
        return rec
    for attempt in range(5):
        try:
            time.sleep(1.35 if not attempt else 15.*attempt)
            url=BASE+f'{r.month}/{r.obsid}/xti/event_cl/ni{r.obsid}_0mpu7_cl.evt.gz'
            resp=S.get(url,timeout=(20,125))
            if resp.status_code==404:
                url=url[:-3];resp=S.get(url,timeout=(20,125))
            if resp.status_code==404:
                return dict(obsid=r.obsid,source=r.source,split=r.split,status='missing',url=url)
            resp.raise_for_status()
            raw=resp.content
            a,record=extract(raw,r)
            break
        except (requests.RequestException,EOFError,gzip.BadGzipFile) as e:
            print('retry',r.obsid,attempt,type(e).__name__,flush=True)
            if attempt==4:raise
    with p.with_suffix('.tmp').open('wb') as stream:np.savez_compressed(stream,**a)
    p.with_suffix('.tmp').replace(p)
    rec=dict(obsid=r.obsid,source=r.source,split=r.split,status='ok' if record['seconds']>0 else 'empty',
             url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),**record)
    q.write_text(json.dumps(rec))
    return rec

def collect(split):
    if split=='late':verify()
    plan=pd.read_csv(ROOT/'visits.csv',dtype={'obsid':str})
    data=plan[plan.split==split].sort_values(['time','obsid'])
    records=[]
    for i,r in enumerate(data.itertuples(),1):
        x=fetch(r);records.append(x)
        if i%10==0 or i in [1,len(data)]:
            print(time.strftime('%H:%M:%S',time.gmtime()),split,i,len(data),
                sum(v.get('selected',0) for v in records),x['status'],flush=True)
            pd.DataFrame(records).to_csv(SCR/f'{split}_progress.csv',index=False)
        if '--one' in sys.argv:return
    q=ROOT/f'{split}_files.csv'
    pd.DataFrame(records).to_csv(q.with_suffix('.tmp'),index=False)
    q.with_suffix('.tmp').replace(q)

if __name__=='__main__':
    group='late' if '--late' in sys.argv else 'blank' if '--blank' in sys.argv else 'early'
    collect(group)
