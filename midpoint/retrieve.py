"""Download each selected sector once. Read only the permitted half in time."""
from pathlib import Path
import hashlib,json,time,sys,io
import numpy as np,pandas as pd,requests
from astropy.io import fits

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
FITS=SCR/'fits'
FITS.mkdir(exist_ok=True,parents=True)
S=requests.Session()
S.headers.update({'User-Agent':'SETI-on-a-Shoestring / eclipsing binaries'})
SEC=86400.
STEP=200./SEC
def sha(p):
    return hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()

def verify():
    for k,v in json.loads((ROOT/'lock.json').read_text()).items():assert sha(ROOT/k)==v,k

def save(d,f):
    p=ROOT/f
    tmp=p.with_suffix('.tmp')
    d.to_csv(tmp,index=False,lineterminator='\n')
    tmp.replace(p)

def name(tic,sector):
    ident=f'{tic:016d}'
    s=f's{sector:04d}'
    version=2 if 74<=sector<=79 else 1
    file=f'hlsp_qlp_tess_ffi_{s}-{ident}_tess_v{version:02d}_llc.fits'
    path='/'.join([s]+[ident[n:n+4] for n in range(0,16,4)]+[file])
    return FITS/file,'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/qlp/'+path

def fetch(r):
    p,url=name(r.tic,r.sector)
    info=dict(tic=r.tic,sector=r.sector,file=p.name)
    if not p.exists():
        for j in range(5):
            time.sleep(1.6+10*j)
            try:
                reply=S.get(url,timeout=(22,100))
                if reply.status_code==404:return dict(**info,status='missing')
                reply.raise_for_status()
                raw=reply.content
                if not raw.startswith(b'SIMPLE') or len(raw)%2880:raise ValueError('incomplete')
                with fits.open(io.BytesIO(raw)) as ff:
                    assert int(ff[0].header['SECTOR'])==r.sector
                    assert int(ff[0].header['TICID'])==r.tic
                    assert {'TIME','SAP_FLUX','QUALITY'}<=set(ff[1].columns.names)
                    assert ff[1].fileinfo()['datLoc']+ff[1].fileinfo()['datSpan']<=len(raw)
                tmp=p.with_suffix('.tmp')
                tmp.write_bytes(raw)
                tmp.replace(p)
                break
            except (requests.RequestException,ValueError,OSError) as exc:
                print('Retry',r.tic,j,type(exc).__name__,flush=True)
                if j==4:return dict(**info,status='failed')
    return dict(**info,status='ok',bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())

def light(r,late=False):
    p,_=name(r.tic,r.sector)
    with fits.open(p,memmap=False) as ff:
        assert int(ff[0].header['TICID'])==r.tic and int(ff[0].header['SECTOR'])==r.sector
        d=ff[1].data
        t=d['TIME'].astype(float)
        assert np.all(np.diff(t[np.isfinite(t)])>0)
        assert abs(np.nanmedian(np.diff(t))/STEP-1.)<.02
        mid=(np.nanmin(t)+np.nanmax(t))/2
        choose=np.isfinite(t)&((t>=mid)==late)
        q=d['QUALITY'][choose]
        y=d['SAP_FLUX'][choose].astype(float)
        good=(q==0)&np.isfinite(y)
        return t[choose][good],y[good],mid

def run():
    if '--preview' in sys.argv:
        from sample import sample
        data=sample(56)[0]
    else:
        data=pd.read_csv(ROOT/'targets.csv')
    rows=[]
    for i,r in enumerate(data.itertuples(),1):
        m=fetch(r)
        rows.append(m)
        if i%20==0 or i in [1,len(data)] or m['status']!='ok':
            print(time.strftime('%H:%M:%S',time.gmtime()),i,len(data),r.tic,m['status'],
                  sum(x.get('bytes',0) for x in rows),flush=True)
            save(pd.DataFrame(rows),'scratch/received.csv')
        if '--one' in sys.argv:return
    q=pd.DataFrame(rows)
    print(q.status.value_counts().to_dict(),flush=True)
    if (q.status=='failed').any():raise RuntimeError('Retry missed visits')
    if '--preview' not in sys.argv:save(q,'files.csv')

if __name__=='__main__':run()
