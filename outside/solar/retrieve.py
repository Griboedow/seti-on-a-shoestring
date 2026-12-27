"""Public SOHO C3 clear images and the Gaia DR3 astrometric reference."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from hashlib import sha256
from pathlib import Path
import time
import pandas as pd
import requests
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SCR = HERE/'scratch'
SCR.mkdir(exist_ok=True)
URL = 'https://lasco-www.nrl.navy.mil/lz/level_05/'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
QUERY = ("SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source "
         "WHERE phot_g_mean_mag<11.5 AND 1=CONTAINS(POINT('ICRS',ra,dec),"
         "CIRCLE('ICRS',231.0,-18.0,12.0))")


def get(name,url,params=None):
    f = SCR/name
    if not f.exists():
        for i in range(4):
            try:
                r = requests.get(url,params=params,timeout=(15,120))
                r.raise_for_status()
                if name.endswith('.fts'):
                    assert r.content.startswith(b'SIMPLE') and len(r.content)>2_000_000
                if name.endswith('.csv'):
                    assert r.content.lower().startswith(b'source_id'),r.text[:150]
                f.write_bytes(r.content)
                break
            except (requests.RequestException,AssertionError):
                if i==3:
                    raise
                time.sleep(4*(2**i))
    return f


def index():
    rows = []
    for day, low, high in [('171113',18,24),('171114',0,8),('171115',18,24),('171116',0,16)]:
        url=URL+day+'/c3/'
        for line in get(day+'.txt',url+'img_hdr.txt').read_text().splitlines():
            p=line.split()
            if len(p)<12 or p[3]!='C3' or not low<=int(p[2][:2])<high:
                continue
            if p[5:7]==['1024','1024'] and p[9:11]==['Clear','Clear']:
                rows.append((day,p[0],url+p[0]))
    return rows


def frame(arg):
    day,name,url=arg
    path = get(name,url)
    h = fits.getheader(path)
    assert h['DETECTOR']=='C3' and h['FILTER']==h['POLAR']=='Clear'
    assert h['NAXIS1']==h['NAXIS2']==1024
    return dict(name=name,block=int(day>'171114'),
                mjd=h['MID_DATE']+h['MID_TIME']/86400,seconds=h['EXPTIME'],
                roll=h['CROTA2'],url=url,sha256=sha256(path.read_bytes()).hexdigest())


def main():
    items=index()
    print(len(items),'selected',flush=True)
    records=[]
    with ThreadPoolExecutor(5) as pool:
        catalog = pool.submit(get,'gaia.csv',GAIA,dict(QUERY=QUERY,REQUEST='doQuery',
                              FORMAT='csv',LANG='ADQL',MAXREC=100000))
        for fut in as_completed([pool.submit(frame,it) for it in items]):
            records.append(fut.result())
            if len(records)%20==0:print(len(records),'images',flush=True)
        path=catalog.result()
    stars=pd.read_csv(path,dtype={'source_id':str})
    stars.columns=stars.columns.str.lower()
    assert 500<len(stars)<100000
    print(len(stars),'stars',flush=True)
    tab=pd.DataFrame(records).sort_values('mjd')
    if (HERE/'frames.csv').exists():
        assert tab.set_index('name').sha256.to_dict()==pd.read_csv(HERE/'frames.csv').set_index('name').sha256.to_dict()
    tab.to_csv(HERE/'frames.csv',index=False,float_format='%.14g')


if __name__=='__main__':
    main()
