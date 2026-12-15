"""Check long-wave pointings near the moving secondary using ESASky."""
from pathlib import Path
import time
import requests
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
SCR.mkdir(exist_ok=True)
TAP = 'https://sky.esa.int/esasky-tap/tap/sync'
COMP = pd.read_csv(ROOT.parent / 'companion' / 'astrometry.csv').iloc[1]


def tap(name, query, url=TAP):
    dest = SCR / (name + '.csv')
    if not dest.exists():
        response = requests.get(url, params=dict(REQUEST='doQuery', LANG='ADQL',
                                                 FORMAT='csv', QUERY=query), timeout=(12, 75))
        response.raise_for_status()
        if response.content.lstrip().startswith(b'<'):
            raise RuntimeError(response.text[:300])
        dest.write_bytes(response.content)
        time.sleep(1.)
    return pd.read_csv(dest)


def epoch(year):
    dec = COMP.DE_ICRS
    ra = COMP.RA_ICRS + (year - 2016.) * COMP.pmRA / 3.6e6 / np.cos(np.radians(dec))
    return ra, dec + (year - 2016.) * COMP.pmDE / 3.6e6


def run():
    specs = [
        ('JWST_images', 2025, 600, 'observations.mv_v_v_esasky_jwst_images_miri_fdw_fdw'),
        ('JWST_spectra', 2025, 600, 'observations.mv_v_v_esasky_jwst_spectra_miri_fdw_fdw'),
        ('Herschel_images', 2011.5, 1800, 'observations.mv_v_v_hsa_esasky_photo_fdw_fdw'),
        ('Herschel_spectra', 2011.5, 1200, 'observations.mv_v_v_hsa_esasky_spectra_fdw_fdw'),
        ('ISO_images', 1997, 720, 'observations.mv_ida_data_fdw'),
        ('ISO_spectra', 1997, 720, 'observations.mv_iso_spectra_fdw'),
        ('AKARI_pointings', 2007, 1260, 'observations.mv_akari_irc_fdw')]
    rows = []
    for tag, year, radius, db in specs:
        ra, dec = epoch(year)
        query = (f"SELECT TOP 200 ra_deg,dec_deg FROM {db} WHERE 1=CONTAINS(POINT('ICRS',ra_deg,dec_deg),"
                 f"CIRCLE('ICRS',{ra:.8f},{dec:.8f},{radius/3600:.8f}))")
        d = tap(tag, query)
        off = np.hypot((d.ra_deg - ra) * np.cos(np.radians(dec)), d.dec_deg - dec) * 3600.
        rows.append(dict(name=tag, table=db, year=year, ra=ra, dec=dec, radius_arcsec=radius,
                         n_rows=len(d), nearest_arcsec=(float(off.min()) if len(d) else None)))
        print(tag, len(d), rows[-1]['nearest_arcsec'], flush=True)
    pd.DataFrame(rows).to_csv(ROOT / 'coverage.csv', index=False, float_format='%.11g')


if __name__ == '__main__':
    run()
