"""Rebuild the public K2 cohort and ESA catalog extracts."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from hashlib import sha256
import time

import requests
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URLS = {
'dt.csv':('https://raw.githubusercontent.com/aedattilo/models_K2/388b509ff92effe9e1fcdb27d61e76d08a7726a3/K2_candidates.csv',
          'b341d3458814650b054a32e07a5466c2cb6ead7233ab3176541c94ba54f14c35'),
'epic.gz':('https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:K2/url/missions/k2/catalogs/k2_ktc_epic_science_v.csv.gz',
           'df206d99f6ea98ffba4cd79ab91e87fc5ceb24d4debd4e08261b4b79451f07e3')}
API = 'https://gea.esac.esa.int/tap-server/tap/async'
QUERY = """SELECT e.source_id, g.ra, g.dec, g.ref_epoch, g.pmra, g.pmdec,
e.g_median, e.frequency, e.frequency_error, e.reference_time,
e.derived_primary_ecl_phase, e.derived_secondary_ecl_phase,
e.derived_primary_ecl_depth, e.derived_secondary_ecl_depth, e.global_ranking
FROM gaiadr4.vari_eclipsing_binary AS e
JOIN gaiadr4.gaia_source AS g ON e.source_id=g.source_id
WHERE e.source_id IN (%s)"""


def cohort():
    for name,(url,checksum) in URLS.items():
        dest = SCR/name
        if not dest.exists():
            r = requests.get(url,timeout=180)
            r.raise_for_status()
            dest.write_bytes(r.content)
        assert sha256(dest.read_bytes()).hexdigest()==checksum
    raw = pd.read_csv(SCR/'dt.csv',skipinitialspace=True)
    t = pd.read_csv(SCR/'epic.gz',usecols=['ktc_k2_id','sci_ra','sci_dec','sci_campaign',
                  'condition_flag','sci_archive_class','kp'],low_memory=False)
    t = t[t.sci_archive_class=='KLC'].rename(columns={'ktc_k2_id':'epicid',
        'sci_campaign':'campaign','sci_ra':'ra','sci_dec':'dec'})
    t.loc[t.campaign==102,'campaign'] = 10
    k = raw.merge(t,on=['epicid','campaign'],how='left',validate='m:1')
    assert len(k)==28029 and k.ra.notna().all() and k.condition_flag.isna().all()
    k = k[k.training_label.isin(['J','C','E'])].copy()
    cand = np.array([.25,1/3,.5,1,2,3,4,5,6,7,8])*.2452
    k['roll'] = (np.abs(k.tce_period.values[:,None]/cand-1)<=.01).any(axis=1)
    k = k[['rowid','epicid','campaign','training_label','roll','tce_period','tce_time0bk','ra','dec','kp']]
    k.to_csv(ROOT/'k2.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    return k



def request(item):
    key,query = item
    dest = SCR/f'{key}.csv'
    if not dest.exists():
        r = requests.post(API,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',
            MAXREC=2000000,QUERY=query,PHASE='RUN'),allow_redirects=False,timeout=90)
        r.raise_for_status()
        url = r.headers['Location'].replace('http://','https://')
        print(key,url,flush=True)
        for _ in range(100):
            time.sleep(3)
            state = requests.get(url+'/phase',timeout=60).text.strip()
            if state=='COMPLETED':
                r = requests.get(url+'/results/result',timeout=180)
                r.raise_for_status()
                assert b'source_id' in r.content[:500] and 0<len(r.content.splitlines())-1<2000000
                dest.write_bytes(r.content)
                break
            if state in ['ERROR','ABORTED']:
                raise RuntimeError(requests.get(url+'/error',timeout=60).text[-600:])
    data = pd.read_csv(dest)
    print(key,len(data),flush=True)
    return data


def nearby(k):
    # footprint.adql uses level-5 source ID cells and their neighbors.
    # Rebuild it and the level-12 center screen with astropy-healpix.
    import astropy_healpix as ah
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    hp = ah.HEALPix(nside=32,order='nested')
    cells = np.unique(hp.lonlat_to_healpix(k.ra.to_numpy()*u.deg,k.dec.to_numpy()*u.deg))
    with np.errstate(invalid='ignore'):
        region = np.unique(np.r_[cells,hp.neighbours(cells).ravel()])
    region = region[region>=0]
    runs = np.split(region,1+np.flatnonzero(np.diff(region)>1))
    ranges = [f'e.source_id BETWEEN {int(a[0])<<49} AND {((int(a[-1])+1)<<49)-1}' for a in runs]
    query = 'select e.source_id from gaiadr4.vari_eclipsing_binary as e where '+' OR '.join(ranges)
    assert query==(ROOT/'footprint.adql').read_text().strip()
    all_ids = request(('coarse',query))
    h = ah.HEALPix(nside=4096,order='nested')
    ra,dec = h.healpix_to_lonlat(all_ids.source_id.values>>35)
    target = SkyCoord(k.ra.values,k.dec.values,unit='deg')
    sep = SkyCoord(ra,dec).match_to_catalog_sky(target)[1].arcsec
    return all_ids.loc[sep<=240].sort_values('source_id').source_id.values


def gaia(ids):
    chunks = [ids[i:i+700] for i in range(0,len(ids),700)]
    work = [(f'gaia{i}',QUERY%','.join(map(str,c))) for i,c in enumerate(chunks)]
    with ThreadPoolExecutor(2) as pool:
        sky = pd.concat(pool.map(request,work))
    missing = np.setdiff1d(ids,sky.source_id)
    if len(missing):
        q = QUERY.replace('JOIN gaiadr4','LEFT OUTER JOIN gaiadr4')%','.join(map(str,missing))
        other = request(('unlocated',q))
        assert np.array_equal(np.sort(other.source_id),missing)
        other[other.ra.isna()].to_csv(ROOT/'unlocated.csv',index=False)
        if other.ra.notna().any():
            sky = pd.concat([sky,other[other.ra.notna()]])
    assert sky.source_id.is_unique
    sky.sort_values('source_id').to_csv(SCR/'models.csv',index=False)


if __name__=='__main__':
    gaia(nearby(cohort()))
