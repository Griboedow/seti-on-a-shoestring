"""Rebuild the individual ESPRESSO cache, keeping only the optical interval."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree
import io
import json
import re
import time

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
ARCHIVE = 'https://dataportal.eso.org/dataPortal/file/'
LINK = 'https://archive.eso.org/datalink/links?ID=ivo://eso.org/ID?'
PARENTS = ['ADP.2021-09-17T12:21:15.593','ADP.2021-09-17T12:39:54.234']
GIT = 'https://raw.githubusercontent.com/astroChasqui/linelists/eed9f7af0d32bfcb437e5838a46e4d4be6a26f13/'
LISTS = {'iron.csv':'4faaed0f30b22ca773245ee8e30838ad8215b42c826cbfc6faf6a82f2d2cce20',
         'other.csv':'0cb5a4d6565777e8cc1f041eaf084ec312b31c25c9ba90808b787272e8694a8c'}


def get(url):
    for delay in [0,5,20,60]:
        time.sleep(delay)
        try:
            r = requests.get(url,timeout=(15,100))
            r.raise_for_status()
            return r.content
        except requests.RequestException as error:
            print(url,error,flush=True)
            if delay==60:
                raise


def ids():
    rows = []
    for night,parent in zip([11,31],PARENTS):
        tree = ElementTree.fromstring(get(LINK+parent))
        keys = [x.get("name") for x in tree.findall(".//{*}FIELD")]
        for item in tree.findall(".//{*}TR"):
            row = dict(zip(keys,[e.text for e in item]))
            if row.get('eso_category')!='ANCILLARY.SPECTRUM' or not row['eso_origfile'].startswith('ES_SFLA_'):
                continue
            url = row['access_url']
            assert url.startswith(ARCHIVE) and re.fullmatch(r'ADP\.[\dT:.-]+',url[len(ARCHIVE):])
            rows.append((night,url[len(ARCHIVE):],row['eso_origfile'],int(row['content_length'])))
    assert len(set(r[1] for r in rows))==84 and sum(r[0]==11 for r in rows)==41
    return sorted(rows,key=lambda r:r[2])


def cache(name):
    return SCR/(name.replace(':','_')+'.npz')


def one(row):
    night,name,original,size = row
    p = cache(name)
    if not p.exists():
        data = get(ARCHIVE+name)
        assert len(data)==size and data.startswith(b'SIMPLE')
        with fits.open(io.BytesIO(data),memmap=False) as hd:
            h,s = hd[0].header,hd[1].data
            assert h['SPECSYS']=='BARYCENT' and h['NCOMBINE']==1 and h['PROG_ID']=='1104.C-0350(T)'
            assert h['EXPTIME']==300 and h['ESO PRO CATG']=='S1D_FINAL_A'
            assert hd[1].header['TUNIT6'].lower()=='angstrom' and h['DATE-OBS'].startswith(f'2021-08-{night}')
            w = s['WAVE_AIR'][0]
            cut = (w>4950)&(w<6850)
            assert np.all(np.diff(w[cut])>0) and cut.sum()>100000
            middle = (w>5690)&(w<5710)&(s['QUAL'][0]==0)
            snr = float(np.nanmedian(s['SNR'][0][middle]))
            meta = dict(night=night,id=name,original=original,size=size,sha256=sha256(data).hexdigest(),
                        utc=h['DATE-OBS'],bjd=h['ESO QC BJD'],berv=h['ESO QC BERV'],exposure=h['EXPTIME'],
                        airmass=(h['ESO TEL1 AIRM END']+h['ESO TEL1 AIRM START'])/2,processing=h['PROCSOFT'],
                        snr=snr,accepted=snr>=60,quality_count=int((s['QUAL'][0][cut]!=0).sum()),
                        qc=h.get('QC_COMM1',''))
            a = {key:s[key][0][cut] for key in ['WAVE_AIR','FLUX','ERR','QUAL','FLUX_CAL','QUAL_CAL','FLUX_CAL_SKYSUB']}
            with p.with_suffix('.tmp').open('wb') as stream:
                np.savez(stream,metadata=json.dumps(meta),**a)
            p.with_suffix('.tmp').replace(p)
        print(name,night,snr,flush=True)
        time.sleep(1)
    with np.load(p) as d:
        return json.loads(d['metadata'].item())


def main():
    SCR.mkdir(exist_ok=True)
    for name,digest in LISTS.items():
        path = SCR/name
        if not path.exists():
            path.write_bytes(get(GIT+name))
        assert sha256(path.read_bytes()).hexdigest()==digest
    with ThreadPoolExecutor(2) as pool:
        catalog = pd.DataFrame(list(pool.map(one,ids()))).sort_values('bjd')
    path = ROOT/'manifest.csv'
    if path.exists():
        old = pd.read_csv(path)
        assert (catalog[['id','sha256']].reset_index(drop=True)==old[['id','sha256']]).all().all()
    catalog.to_csv(path,index=False,float_format='%.15g')
    print(catalog.groupby('night').accepted.agg(['size','sum']))


if __name__=='__main__':
    main()
