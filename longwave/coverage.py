"""Reproduce the complementary pointing, catalogue and bibliography checks."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from astropy.table import Table
from retrieve import ROOT,get

def tap(name,base,query):
    p=get(name+'.csv',base,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
    return pd.read_csv(p)

def epoch(year):
    return 91.375152542+(year-2016)*290.18905752/3.6e6/np.cos(np.deg2rad(60.819401064)), 60.819401064-(year-2016)*788.78176864/3.6e6

def region(spec):
    name,year,radius,db=spec
    ra,dec=epoch(year)
    if db.startswith('observations.'):
        q=(f"SELECT TOP 200 ra_deg,dec_deg FROM {db} WHERE 1=CONTAINS(POINT('ICRS',ra_deg,dec_deg),"
           f"CIRCLE('ICRS',{ra:.8f},{dec:.8f},{radius/3600:.8f}))")
        d=tap(name,'https://sky.esa.int/esasky-tap/tap/sync',q)
        off=np.hypot((d.ra_deg-ra)*np.cos(np.deg2rad(dec)),d.dec_deg-dec)*3600
        kind='ESASky pointing centre'
    else:
        p=get(name+'.tbl','https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',dict(
            catalog=db,spatial='cone',objstr=f'{ra:.8f} {dec:+.8f}',radius=radius,
            radunits='arcsec',outfmt=1))
        d=Table.read(p,format='ascii.ipac').to_pandas()
        off=d.dist
        kind='IRSA catalogue'
    print(name,len(d),flush=True)
    return dict(name=name,method=kind,table=db,year=year,ra=ra,dec=dec,radius_arcsec=radius,
                n_rows=len(d),nearest_arcsec=(float(off.min()) if len(d) else None))

def run():
    specs=[
        ('JWST_images',2024.5,600,'observations.mv_v_v_esasky_jwst_images_miri_fdw_fdw'),
        ('JWST_spectra',2024.5,600,'observations.mv_v_v_esasky_jwst_spectra_miri_fdw_fdw'),
        ('Herschel_images',2011.5,1800,'observations.mv_v_v_hsa_esasky_photo_fdw_fdw'),
        ('Herschel_spectra',2011.5,1200,'observations.mv_v_v_hsa_esasky_spectra_fdw_fdw'),
        ('ISO_images',1997,720,'observations.mv_ida_data_fdw'),
        ('ISO_spectra',1997,720,'observations.mv_iso_spectra_fdw'),
        ('AKARI_pointings',2007,1260,'observations.mv_akari_irc_fdw'),
        ('AKARI_IRC',2006.7,30,'akari_irc'),('AKARI_FIS',2006.7,60,'akari_fis'),
        ('IRAS_PSC',1983.5,90,'iraspsc'),('IRAS_FSC',1983.5,90,'irasfsc'),
        ('MSX',1996.5,45,'msxc6')]
    with ThreadPoolExecutor(2) as ex:
        rows=list(ex.map(region,specs))
    pd.DataFrame(rows).to_csv(ROOT/'coverage.csv',index=False,float_format='%.10g')
    r=tap('literature','https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
          "SELECT r.bibcode, r.title, r.doi FROM ref AS r JOIN has_ref AS h ON r.oidbib=h.oidbibref "
          "JOIN basic AS b ON b.oid=h.oidref WHERE b.main_id='G    249-36'")
    r[['bibcode','doi']].sort_values('bibcode').to_csv(ROOT/'references.csv',index=False)
    print('SIMBAD references',len(r))

if __name__=='__main__':
    run()
