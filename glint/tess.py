"""Index the two-minute SPOC light curves, downloading one time range at a time."""
from pathlib import Path
import numpy as np,pandas as pd,requests,xml.etree.ElementTree as ET
import time,sys,hashlib,io
from astropy.io import fits
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
TIC=261136679
URL='https://stpubdata.s3.amazonaws.com/'
COLS=['TIME','QUALITY','PDCSAP_FLUX','SAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2','CADENCENO']

def request(s,url,**params):
    for delay in (1,5,20,60):
        try:
            r=s.get(url,params=params,timeout=(12,90))
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if delay==60:raise
            time.sleep(delay)

def index():
    s=requests.Session()
    ident=f'{TIC:016d}'
    out=[]
    for sector in range(1,111):
        p=SCR/f'index{sector:03d}.xml'
        prefix=f'tess/public/tid/s{sector:04d}/'+'/'.join(ident[j:j+4] for j in range(0,16,4))+'/'
        if not p.exists():p.write_bytes(request(s,URL,**{'list-type':2,'prefix':prefix}))
        root=ET.fromstring(p.read_bytes())
        assert root.find('{*}IsTruncated').text=='false'
        found=sorted((r.find('{*}Key').text,int(r.find('{*}Size').text)) for r in root.findall('.//{*}Contents')
            if r.find('{*}Key').text.endswith('-s_lc.fits'))
        if found:
            key,size=found[-1]
            out.append(dict(sector=sector,products=len(found),bytes=size,url=URL+key))
        if sector%10==0:print(sector,len(out),flush=True)
    pd.DataFrame(out).to_csv(ROOT/'sectors.csv',index=False)
    print([x['sector'] for x in out])

def path(sec):return SCR/f's{sec:04d}.npz'

def get(group):
    s=requests.Session()
    data=pd.read_csv(ROOT/'sectors.csv')
    rows=[]
    for r in data.itertuples():
        if ('early' if r.sector<=39 else 'late')!=group:continue
        p=path(r.sector)
        if not p.exists():
            raw=request(s,r.url)
            assert len(raw)==r.bytes and raw.startswith(b'SIMPLE')
            with fits.open(io.BytesIO(raw)) as a:
                h=a[0].header
                assert h['TICID']==TIC and h['SECTOR']==r.sector and a[1].header['TIMESYS']=='TDB'
                assert abs(a[1].header['TIMEDEL']-1/720.)<1.e-6
                d={k:np.asarray(a[1].data[k]) for k in COLS}
                meta=dict(sha256=hashlib.sha256(raw).hexdigest(),camera=int(h['CAMERA']),ccd=int(h['CCD']),
                     crowding=a[1].header['CROWDSAP'],aperture=a[1].header['FLFRCSAP'])
                with p.with_suffix('.tmp').open('wb') as f:np.savez(f,**d,**meta)
                p.with_suffix('.tmp').replace(p)
        with np.load(p) as g:
            t=g['TIME']
            rows.append(dict(sector=r.sector,start=np.nanmin(t),end=np.nanmax(t),n=len(t),bytes=r.bytes,
                    **{k:g[k].item() for k in g.files if k not in COLS}))
        print(group,rows[-1]['sector'],len(rows),flush=True)
    pd.DataFrame(rows).to_csv(ROOT/f'{group}_files.csv',index=False)

if __name__=='__main__':
    if len(sys.argv)==1:index()
    else:
        assert sys.argv[1] in ('early','late')
        if sys.argv[1]=='late':assert (ROOT/'prediction.csv').exists()
        get(sys.argv[1])
