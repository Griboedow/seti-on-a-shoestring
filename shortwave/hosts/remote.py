"""Rebuild the direct Gaia DR3 and epoch-corrected AllWISE matches."""
import requests
import pandas as pd
import numpy as np
from pathlib import Path

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'

def collect(d):
    p=DATA/'gaia_rv.csv'
    if not p.exists():
        q=('SELECT source_id,radial_velocity,radial_velocity_error,teff_gspphot,logg_gspphot,'
           'non_single_star,phot_variable_flag FROM gaiadr3.gaia_source WHERE source_id IN ('+
           ','.join(map(str,d.id))+')')
        r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',
                        data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=(15,180))
        r.raise_for_status()
        assert r.content.startswith(b'source_id')
        p.write_bytes(r.content)
    gaia=pd.read_csv(p).rename(columns={'source_id':'id'})
    assert set(d.id)==set(gaia.id)
    gaia.to_csv(ROOT/'gaia.csv',index=False)
    path=DATA/'wise_irsa.csv'
    if not path.exists():
        q=('SELECT t.irow,w.designation,w.ra,w.dec,w.w1mpro,w.w1sigmpro,w.w2mpro,w.w2sigmpro,'
           'w.w3mpro,w.w3sigmpro,w.w4mpro,w.w4sigmpro,w.w3snr,w.w4snr,w.w3rchi2,w.w4rchi2,'
           'w.nb,w.na,w.w3sat,w.w4sat,w.cc_flags,w.ext_flg,w.ph_qual,w.var_flg,w.moon_lev '
           'FROM allwise_p3as_psd w, TAP_UPLOAD.src t WHERE '
           'CONTAINS(POINT(w.ra,w.dec),CIRCLE(t.ra10,t.dec10,0.004166667))=1')
        table=d[['ra10','dec10']].copy()
        table['irow']=np.arange(len(table))
        r=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',
                        data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,UPLOAD='src,param:table'),
                        files={'table':('coords.csv',table.to_csv(index=False).encode(),'text/csv')},timeout=(12,160))
        r.raise_for_status()
        assert r.content.startswith(b'irow,')
        path.write_bytes(r.content)
    wise=pd.read_csv(path,dtype={'cc_flags':str,'var_flg':str,'moon_lev':str})
    wise['id']=d.id.to_numpy()[wise.irow]
    points=d.iloc[wise.irow]
    wise['offset']=3600*np.hypot((wise.ra.to_numpy()-points.ra10.to_numpy())*
                                 np.cos(np.radians(points.dec10.to_numpy())),wise.dec.to_numpy()-points.dec10.to_numpy())
    wise.sort_values(['id','offset']).to_csv(ROOT/'allwise.csv',index=False)
