"""Reproduce the Spitzer archive query, downloads and field references."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
import pandas as pd
from astropy.table import Table

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)

def get(key,url,params=None):
    p=DATA/key
    if not p.exists():
        for retry in range(3):
            try:
                r=requests.get(url,params=params,timeout=(12,120))
                r.raise_for_status()
                if key.endswith('.fits'):
                    assert r.content.startswith(b'SIMPLE')
                else:
                    assert not r.content.lstrip().startswith(b'<')
                p.write_bytes(r.content)
                break
            except Exception:
                if retry==2:
                    raise
    return p

def download(url):
    return get(url.split('/')[-1],url)

def sia(kind):
    args=dict(POS='CIRCLE 91.37424 60.82061 0.003',COLLECTION=kind,RESPONSEFORMAT='csv')
    return get(kind+'.csv','https://irsa.ipac.caltech.edu/SIA',args)

def field():
    g=get('gaia.csv','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',
        LANG='ADQL',FORMAT='csv',QUERY="select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp "
        "from gaiadr3.gaia_source where contains(point('ICRS',ra,dec),circle('ICRS',91.374,60.821,0.09))=1 "
        "and phot_g_mean_mag<19"))
    p=get('slphot.tbl','https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',dict(
        catalog='slphotdr4',spatial='cone',objstr='91.37396 +60.82097',radius=95,
        radunits='arcsec',outfmt=1))
    d=Table.read(p,format='ascii.ipac').to_pandas()
    d['objid ra dec m1_fluxflag m1_f_psf m1_df_psf m1_f_ap m1_df_ap m1_snr m1_coverage dist'.split()].to_csv(
        ROOT/'field.csv',index=False)
    return pd.read_csv(g)

def run():
    d=pd.read_csv(sia('spitzer_sha'))
    d['suffix']=d.access_url.str.split('_').str[-1]
    d=d.sort_values(['t_min','suffix'])
    cols=['energy_bandpassname','obs_id','proposal_id','target_name','t_min','t_max',
          't_exptime','s_pixel_scale','access_url']
    frames=d[d.suffix=='bcd.fits'][cols]
    assert len(frames)==44 and frames.obs_id.nunique()==1
    frames.to_csv(ROOT/'frames.csv',index=False)
    use=(d.suffix.isin(['maic.fits','mfilt.fits','munc.fits','mfunc.fits','mcov.fits','mfcov.fits'])|
         ((d.energy_bandpassname=='MIPS24')&d.suffix.isin(['bcd.fits','ebcd.fits'])))
    # IRSA can append unquoted JSON in the cloud_access column. The URL is
    # earlier, with a fixed column number and a comma-free proposal title here.
    rows=sia('spitzer_seip').read_text().splitlines()
    independent=[a.split(',')[15] for a in rows[1:] if a and a.split(',')[4]=='science']
    extra=list(d[use].access_url)+independent
    assert all(url.startswith('https://irsa.ipac.caltech.edu/data/SPITZER/') for url in extra)
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(download,extra))
    pd.Series(extra,name='access_url').to_csv(ROOT/'products.csv',index=False)
    field()
    print('Retrieved',len(extra),'products for a single visit.')

if __name__=='__main__':
    run()
