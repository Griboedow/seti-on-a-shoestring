"""Small Gaia DR4 kinematic subsample without any infrared measurements."""
from pathlib import Path
import time, json, hashlib, sys, gzip, io
from urllib.parse import urljoin, urlsplit
import requests
import pandas as pd

HERE = Path(__file__).resolve().parent
SCR = HERE/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://gea.esac.esa.int/tap-server/tap/'
SESSION=requests.Session()
SESSION.headers.update({'User-Agent':'encounter-pairs/1.0'})
FILTER="""g.parallax>6.15 AND g.phot_g_mean_mag-1.6*g.bp_rp BETWEEN 6.8 AND 10.8
AND g.bp_rp BETWEEN 0.6 AND 3.4 AND abs(g.b)>15 AND g.radial_velocity_error<2
AND g.rv_nb_transits>=7 AND g.ruwe<1.3 AND g.ipd_frac_multi_peak<=1
AND g.unreliable_astrometry='false' AND g.unreliable_g_photometry='false'
AND (g.rv_renormalised_gof IS NULL OR g.rv_renormalised_gof<4)
AND g.blended=0 AND g.parallax_over_error>100 AND g.tentative_parallax_bias IS NOT NULL"""
COLS="""source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,
parallax_pmra_corr,parallax_pmdec_corr,pmra_pmdec_corr,radial_velocity,radial_velocity_error,
rv_nb_transits,rv_renormalised_gof,radial_velocity_origin,rv_invalid_reason,fraction_double_lined,
rv_assumed_sb2,phot_g_mean_mag,bp_rp,ruwe,b,ecl_lat,ipd_frac_multi_peak,tentative_parallax_bias,
phot_bp_mean_flux_over_error,phot_rp_mean_flux_over_error,phot_g_mean_flux_over_error,ref_epoch"""
ASTRO=f"""SELECT {','.join('g.'+k.strip() for k in COLS.split(','))}
FROM gaiadr4.gaia_source AS g WHERE {FILTER}"""

def retrieve(query, tag, maximum=1000000):
    query=' '.join(query.split())
    key=hashlib.sha256(query.encode()).hexdigest()[:14]
    job=SCR/(key+'.url')
    final=SCR/(tag+'.parquet')
    meta=SCR/(tag+'.json')
    if final.exists() and meta.exists() and json.loads(meta.read_text())['key']==key:
        return pd.read_parquet(final)
    if not job.exists():
        r=SESSION.post(URL+'async',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',
           MAXREC=maximum,QUERY=query,PHASE='RUN'),timeout=(15,100),allow_redirects=False)
        if 'location' not in r.headers:
            raise RuntimeError(f'{r.status_code} {r.text[:280]}')
        loc=urljoin(URL+'async',r.headers['location'])
        if urlsplit(loc).hostname!='gea.esac.esa.int': raise ValueError('unexpected host')
        job.write_text(loc)
    u=job.read_text().rstrip('/')
    while True:
        r=SESSION.get(u+'/phase',timeout=(15,60))
        r.raise_for_status()
        state=r.text.strip()
        print(tag, state[:25], flush=True)
        if state=='COMPLETED':break
        if state in ['ABORTED','ERROR']:
            print(SESSION.get(u+'/error',timeout=(15,60)).text[:600])
            job.unlink()
            raise RuntimeError('TAP job failed')
        if state=='PENDING':
            SESSION.post(u+'/phase',data={'PHASE':'RUN'},timeout=(15,60))
        time.sleep(35)
    r=SESSION.get(u+'/results/result',timeout=(15,280))
    r.raise_for_status()
    buf=r.content
    if buf[:2]==b'\x1f\x8b':
        buf=gzip.decompress(buf)
    df=pd.read_csv(io.BytesIO(buf),dtype={'source_id':'int64','dr3_source_id':'Int64'})
    if not 0<len(df)<maximum or 'source_id' not in df: raise ValueError(('TAP result problem',df.shape))
    print(tag,len(df),len(buf),'bytes uncompressed',flush=True)
    df.to_parquet(final,index=False)
    meta.write_text(json.dumps(dict(key=key,query=query,rows=len(df),bytes=len(buf),
            sha256=hashlib.sha256(buf).hexdigest()),indent=2))
    return df


def sector(q, cell):
    assert 0<=cell<12
    return q+f' AND g.source_id BETWEEN {cell<<59} AND {((cell+1)<<59)-1}'

def optical_sample():
    parts = []
    for k in range(12):
        data = retrieve(sector(ASTRO,k),f'astro{k:02d}')
        assert data.source_id.is_unique
        parts.append(data)
    df=pd.concat(parts,ignore_index=True).sort_values('source_id').reset_index(drop=True)
    assert df.source_id.is_unique
    return df

if __name__=='__main__':
    data=optical_sample()
    print(len(data),data.source_id.nunique())
