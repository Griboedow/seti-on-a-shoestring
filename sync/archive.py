"""Read only the requested stage of the public two-minute TESS archive."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib,io,threading,time
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from astropy.io import fits
from metadata import ROOT,CACHE,session

BUCKET='https://stpubdata.s3.amazonaws.com/'
COLS={'time':'TIME','cad':'CADENCENO','flag':'QUALITY','pdc':'PDCSAP_FLUX','sap':'SAP_FLUX',
      'epdc':'PDCSAP_FLUX_ERR','esap':'SAP_FLUX_ERR','background':'SAP_BKG',
      'cx':'MOM_CENTR1','cy':'MOM_CENTR2'}
LOCAL=threading.local()
LOCK=threading.Lock()
TIMEOUT=80


def client():
    if not hasattr(LOCAL,'s'):LOCAL.s=session()
    return LOCAL.s


def prefix(tic,sector):
    ident=f'{int(tic):016d}'
    return f'tess/public/tid/s{int(sector):04d}/'+'/'.join(ident[j:j+4] for j in range(0,16,4))+'/'


def products(tic,sector):
    path=CACHE/f'list_{tic}_{sector}.xml'
    if not path.exists():
        r=client().get(BUCKET,params={'list-type':2,'prefix':prefix(tic,sector)},timeout=TIMEOUT)
        r.raise_for_status()
        path.write_bytes(r.content)
    xml=ET.fromstring(path.read_bytes())
    return [(v.find('{*}Key').text,int(v.find('{*}Size').text)) for v in xml.findall('.//{*}Contents')]


def find(tic,sector):
    allfiles=sorted(k for k,_ in products(tic,sector) if k.endswith('-s_lc.fits'))
    if len(allfiles)==0:return None
    return allfiles[-1].split('/')[-1].replace(f'{tic:016d}','{tic}')


def get_name(tic,sector):
    p=CACHE/f'pattern_{sector}.txt'
    if not p.exists():
        with LOCK:
            if not p.exists():
                name=find(tic,sector)
                if name:p.write_text(name)
    return p.read_text() if p.exists() else None


def lcpath(tic,sector):
    return CACHE/f'lc_{int(tic)}_{int(sector)}.npz'


def load(tic,sector):
    with np.load(lcpath(tic,sector),allow_pickle=False) as data:
        return {k:data[k] for k in COLS}


def download(row):
    tic,sec=int(row.TICID),int(row.sector)
    p=lcpath(tic,sec)
    basic=dict(TICID=tic,sector=sec)
    try:
        if not p.exists():
            name=get_name(tic,sec)
            if name is None:return dict(**basic,status='not_listed')
            url=BUCKET+prefix(tic,sec)+name.format(tic=f'{tic:016d}')
            r=client().get(url,timeout=TIMEOUT)
            if r.status_code in (403,404):
                new=find(tic,sec)
                if new is None:return dict(**basic,status='not_listed')
                url=BUCKET+prefix(tic,sec)+new.format(tic=f'{tic:016d}')
                r=client().get(url,timeout=TIMEOUT)
            r.raise_for_status()
            with fits.open(io.BytesIO(r.content),memmap=False) as hd:
                a,b=hd[0].header,hd[1].header
                assert int(a['TICID'])==tic and int(a['SECTOR'])==sec
                assert int(a['CAMERA'])==int(row.Camera) and int(a['CCD'])==int(row.CCD)
                assert abs(float(b['TIMEDEL'])*86400.-120.)<.1
                assert b['BJDREFI']==2457000 and b['BJDREFF']==0.
                dat={k:hd[1].data[name].astype('i8' if k in ('cad','flag') else 'f8') for k,name in COLS.items()}
                assert np.all(np.diff(dat['cad'])>0)
                meta=dict(**basic,status='ok',camera=int(a['CAMERA']),ccd=int(a['CCD']),
                          crowd=float(b.get('CROWDSAP',np.nan)),flux_fraction=float(b.get('FLFRCSAP',np.nan)),
                          n=len(dat['cad']),ra_header=float(a['RA_OBJ']),dec_header=float(a['DEC_OBJ']),
                          first_cadence=int(dat['cad'][0]),last_cadence=int(dat['cad'][-1]),
                          url=url,sha256=hashlib.sha256(r.content).hexdigest(),size=len(r.content))
                np.savez_compressed(p,**dat,**meta)
            time.sleep(.2)
        with np.load(p,allow_pickle=False) as f:
            return {k:f[k].item() for k in f.files if k not in COLS}
    except Exception as exc:
        # Keep a machine-readable cause without exposing system paths or URLs.
        return dict(**basic,status=type(exc).__name__)


def main(stage):
    paths={'discovery':'forecast.csv','holdout':'conditional.csv','controls':'controls_plan.csv'}
    if stage not in paths:raise ValueError(stage)
    plan=pd.read_csv(ROOT/paths[stage])
    if stage=='discovery':plan=plan[plan.role=='discovery']
    if stage=='holdout':assert (plan.role=='holdout').all()
    plan=plan.sort_values(['sector','TICID']).drop_duplicates(['sector','TICID'])
    results=[]
    with ThreadPoolExecutor(2) as pool:
        for i,z in enumerate(pool.map(download,plan.itertuples()),1):
            results.append(z)
            if i%20==0 or i==len(plan):
                done=pd.DataFrame(results)
                print(stage,i,len(plan),done.status.value_counts().to_dict(),int(done['size'].sum()) if 'size' in done else 0,flush=True)
                done.to_csv(ROOT/f'manifest_{stage}.csv',index=False,float_format='%.15g')


if __name__=='__main__':
    import sys
    main(sys.argv[1])
