"""Collect published parameters and target-list positions. No light curves are opened."""
from __future__ import annotations
from pathlib import Path
import csv, gzip, hashlib, time
from urllib.parse import urlencode
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

BASE_DIR = Path(__file__).resolve().parent
ROOT = BASE_DIR / 'scratch'
ROOT.mkdir(exist_ok=True)
BASE = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
QLP = 'https://archive.stsci.edu/hlsps/qlp/target_lists/s{:04d}.csv'
SECTORS = range(56,94)
CATS = {
 'rowan': ('J/MNRAS/517/2190/table',
  ['recno','ID','ASASSN','RAJ2000','DEJ2000','(R1+R2)/a','Teff2/Teff1','Per','e','Omega','i','t0','Statg','Statv','Chi2','RotFlag','GaiaDR3','Gmag','BP-RP','Vmag','gmag','Ampg','AmpV','rpgeo']),
}
S=requests.Session()
S.headers.update({'User-Agent':'eb-metadata/1.0 scholarly metadata crossmatch'})

def fetch_catalog(name):
    src, cols = CATS[name]
    store = ROOT / (name+'.tsv.gz')
    if not store.exists():
        url = BASE+'?'+urlencode({'-source':src,'-out':','.join(cols),'-out.max':'unlimited'})
        print('Metadata',name,url,flush=True)
        for attempt in range(3):
            try:
                r = S.get(url,timeout=(15,100))
                r.raise_for_status()
                if b'#Table' not in r.content or b'#ERROR' in r.content:
                    raise ValueError(r.text[-300:])
                tmp = store.with_suffix('.partial')
                tmp.write_bytes(gzip.compress(r.content,compresslevel=5,mtime=0))
                tmp.replace(store)
                break
            except (requests.RequestException,ValueError):
                if attempt==2: raise
                time.sleep(6+10*attempt)
        time.sleep(1.3)
    raw=gzip.decompress(store.read_bytes()).decode('utf-8')
    data=[s for s in raw.splitlines() if s and not s.startswith('#')]
    assert set(cols)<=set(data[0].split('\t')), (cols,data[0])
    rows=csv.reader([data[0],*data[3:]],delimiter='\t')
    headers=next(rows)
    out=pd.DataFrame([[s.strip()for s in row]for row in rows],columns=headers)
    if name=='rowan':
        out=out.rename(columns={'(R1+R2)/a':'rsum','Teff2/Teff1':'tratio','GaiaDR3':'GaiaDR3_truncated'})
    if name=='rowan': assert len(out)==35576,len(out)
    print(name,len(out),out.columns.tolist(),flush=True)
    out.to_csv(ROOT/(name+'.csv'),index=False)
    return out

def index_file(sector):
    return ROOT / 'lists' / f's{sector:04d}.csv'
def collect_lists():
    (ROOT/'lists').mkdir(exist_ok=True)
    records=[]
    for sec in SECTORS:
        url=QLP.format(sec)
        path=index_file(sec)
        if not path.exists():
            for n in range(3):
                tmp=path.with_suffix('.partial')
                try:
                    with S.get(url,timeout=(20,85),stream=True) as resp:
                        if resp.status_code!=200:
                            raise ValueError(f'{sec}: HTTP {resp.status_code}')
                        with tmp.open('wb') as fp:
                            for block in resp.iter_content(2**19):
                                fp.write(block)
                    if tmp.stat().st_size<2000000 or b'TIC' not in tmp.open('rb').read(80).upper():
                        raise ValueError(f'{sec}: truncated or unrecognised header')
                    tmp.replace(path)
                    break
                except (requests.RequestException,ValueError) as err:
                    print(err,flush=True)
                    if n==2: break
                    time.sleep(8+12*n)
            time.sleep(1.0)
        if path.exists():
            data=path.read_bytes()
            row=dict(sector=sec,url=url,bytes=len(data),rows=len(data.splitlines())-1,sha256=hashlib.sha256(data).hexdigest())
            print(sec,row['bytes'],row['rows'],flush=True)
            del data
            records.append(row)
            pd.DataFrame(records).to_csv(ROOT/'sector_lists.csv',index=False)
    assert len(records)==len(SECTORS)
MAX_SEP=8.0  # Loose metadata join in arcseconds. No science cuts or source approval.
ARC=180/np.pi*3600
def xyz(ra,de):
    r,d=np.radians(ra),np.radians(de)
    return np.column_stack((np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)))
def arc(d):
    return 2*ARC*np.arcsin(np.clip(np.asarray(d)*0.5,-1,1))
def xmatch(sec,targets,sky):
    path=index_file(sec)
    # QLP publishes one row per target, with no magnitudes.
    q=pd.read_csv(path,header=0,names=['TIC','ra','dec'],dtype={'TIC':np.int64,'ra':float,'dec':float})
    assert np.isfinite(q.to_numpy()).all() and q.TIC.min()>0
    q=q.drop_duplicates('TIC').reset_index(drop=True)
    v=xyz(q.ra,q.dec)
    k=cKDTree(v)
    links=k.query_ball_point(sky,r=2*np.sin(MAX_SEP/(2*ARC)))
    ij=np.array([(i,j)for i,match in enumerate(links)for j in match],dtype=int)
    ii,jj=ij[:,0],ij[:,1]
    near=k.query(v[jj],k=2)
    nn=np.where(near[1][:,0]==jj,near[1][:,1],near[1][:,0])
    out=pd.DataFrame(dict(recno=targets.recno.to_numpy()[ii],sector=sec,TIC=q.TIC.to_numpy()[jj],
              ra=q.ra.to_numpy()[jj],dec=q.dec.to_numpy()[jj],
              sep_arcsec=arc(np.linalg.norm(sky[ii]-v[jj],axis=1)).round(5),
              other_TIC=q.TIC.to_numpy()[nn],other_arcsec=arc(np.linalg.norm(v[jj]-v[nn],axis=1)).round(4),
              n_other_63=k.query_ball_point(v[jj],2*np.sin(63/(2*ARC)),return_length=True)-1,
              n_other_105=k.query_ball_point(v[jj],2*np.sin(105/(2*ARC)),return_length=True)-1))
    out['n_tic_sector']=out.groupby('recno').TIC.transform('nunique')
    out['n_eb_sector']=out.groupby('TIC').recno.transform('nunique')
    out=out.sort_values(['recno','sep_arcsec','TIC']).reset_index(drop=True)
    print(sec,'matches',len(out),'distinct targets',out.recno.nunique(),flush=True)
    return out


def run():
    fetch_catalog('rowan')
    collect_lists()
    expected=pd.read_csv(BASE_DIR/'sector_lists.csv')
    actual=pd.read_csv(ROOT/'sector_lists.csv')
    assert list(actual.sha256)==list(expected.sha256)
    targets=pd.read_csv(ROOT/'rowan.csv')
    sky=xyz(targets.RAJ2000,targets.DEJ2000)
    (ROOT/'matches').mkdir(exist_ok=True)
    for sec in SECTORS:
        xmatch(sec,targets,sky).to_csv(ROOT/'matches'/f's{sec:04d}.csv',index=False)

if __name__=='__main__':run()
