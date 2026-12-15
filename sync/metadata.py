"""Collect trigger and exposure metadata only. No photometry in this step."""
from pathlib import Path
from urllib.parse import urljoin
from concurrent.futures import ThreadPoolExecutor
import hashlib, json, time, requests, re, sys, zipfile
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parent
CACHE=ROOT/'cache'
CACHE.mkdir(exist_ok=True)
TESS='https://tess.mit.edu/public/target_lists/target_lists.html'
TIMES='https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv'
SWIFT='https://swift.gsfc.nasa.gov/archive/grb_table.html/table.php'
GAIA='https://gea.esac.esa.int/tap-server/tap/sync'
QUERY="""SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,
radial_velocity,radial_velocity_error,phot_g_mean_mag,bp_rp,ruwe,nu_eff_used_in_astrometry,
astrometric_params_solved,ecl_lat FROM gaiadr3.gaia_source
WHERE parallax >= 9.95 AND phot_g_mean_mag BETWEEN 6.0 AND 14.5 AND ruwe < 1.25
AND astrometric_params_solved=31 AND parallax_over_error > 100"""
COLUMNS=('grb_time grb_trigger bat_ra bat_dec bat_t90 bat_fluence bat_err_fluence '
         'bat_1s_peak_flux xrt_ra xrt_dec xrt_err_radius uvot_ra uvot_dec uvot_err_radius redshift')
NSECTOR=96


def session():
    s=requests.Session()
    s.mount('https://',HTTPAdapter(max_retries=Retry(total=3,backoff_factor=1.5,status_forcelist=[429,500,502,503,504])))
    return s


def cached(name,url,params=None,s=None):
    f=CACHE/name
    if not f.exists():
        r=(s or session()).get(url,params=params,timeout=140)
        r.raise_for_status()
        f.write_bytes(r.content)
    return f


def tess():
    s=session()
    h=cached('tess.txt',TESS,s=s).read_text(encoding='utf-8')
    span=cached('sectorsq.txt',TIMES,s=s)
    links=re.findall(r'2m/all_targets_S\d+_v\d+\.csv',h)
    urls={int(re.search('S([0-9]+)',l)[1]):urljoin(TESS,l) for l in links}
    for i in range(1,NSECTOR+1):
        p=cached(f'sector_{i:03}.csv',urls[i],s=s)
        assert b'TICID' in p.read_bytes()[:1500] or b'TIC ID' in p.read_bytes()[:1500]
        if i%10==0:print(i,'target lists',flush=True)
        time.sleep(.25)


def today():
    params={'obs':'Swift','year':'All Years','restrict':'redshifts',**{k:1 for k in COLUMNS.split()}}
    h=cached('swift_all.html',SWIFT,params).read_text(encoding='utf-8',errors='replace')
    path=re.search(r'/archive/grb_table/tmp/grb_table_\d+.txt',h)[0]
    f=cached('swift_all.tsv',urljoin(SWIFT,path))
    print('Swift',len(f.read_bytes()),len(f.read_bytes().splitlines())-1,flush=True)


def gaia():
    p=cached('nearby.csv',GAIA,{'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','MAXREC':500000,'QUERY':QUERY})
    assert p.read_bytes().startswith(b'source_id,')
    count=len(p.read_bytes().splitlines())-1
    print('Gaia',len(p.read_bytes()),count,flush=True)
    assert 50000<count<500000


def zero_point(tab):
    # Load the official five-parameter corrections from the pinned PyPI wheel
    # inside the private cache, without installing packages into the project.
    whl='gaiadr3_zeropoint-0.1.0-py3-none-any.whl'
    meta=json.loads(cached('gaiapkg.txt','https://pypi.org/pypi/gaiadr3-zeropoint/0.1.0/json').read_text(encoding='utf-8'))
    f=cached('gaiawhl.txt',next(x['url'] for x in meta['urls'] if x['filename']==whl))
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='39b6ab4c58807a5313674767b494684bd8bea263b3c55a4ea489c8b13b1fe7fb'
    with zipfile.ZipFile(f) as z:
        for name in z.namelist():
            if name.startswith('zero_point/'):z.extract(name,CACHE)
    sys.path.insert(0,str(CACHE))
    from zero_point import zpt
    zpt.load_tables()
    return zpt.get_zpt(tab.phot_g_mean_mag.to_numpy(),tab.nu_eff_used_in_astrometry.to_numpy(),
                       np.full(len(tab),np.nan),tab.ecl_lat.to_numpy(),tab.astrometric_params_solved.to_numpy(),
                       _warnings=False)


def provenance():
    manifest=[]
    for f in [CACHE/'nearby.csv',CACHE/'swift_all.tsv',CACHE/'sectorsq.txt',*sorted(CACHE.glob('sector_*.csv'))]:
        manifest.append(dict(name=f.name,size=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
    (ROOT/'source_hashes.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        for fut in [pool.submit(f) for f in (today,gaia,tess)]:fut.result()
    provenance()
