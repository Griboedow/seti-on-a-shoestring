"""VISTA Hemisphere Survey data at the Legacy Survey model position."""
import hashlib
import io
import time
import requests
import numpy as np
import pandas as pd
from astropy.io import fits
from coverage import ROOT, SCR, tap

OBS = 'https://archive.eso.org/tap_obs/sync'
CAT = 'https://archive.eso.org/tap_cat/sync'
SODA = 'https://dataportal.eso.org/dataPortal/soda/sync'
REGION = '319.113 -28.49888 0.045'


def catalogues():
    cols = ['SOURCENAME', 'SOURCEID', 'RA2000', 'DEC2000', 'PSTAR', 'PGALAXY', 'PSATURATED', 'MERGEDCLASS']
    for band in ['Y', 'J', 'KS']:
        cols.extend(band + k for k in ['APERMAG3', 'APERMAG3ERR', 'PPERRBITS', 'ELL', 'CLASS', 'MJD'])
    sources = tap('vhs_field', f"SELECT TOP 4000 {','.join(cols)} FROM safcat.VHS_CAT_V3 "
                  "WHERE 1=CONTAINS(POINT('ICRS',RA2000,DEC2000),CIRCLE('ICRS',319.113,-28.49888,0.055))", CAT)
    frames = tap('vhs_headers', "SELECT TOP 200 * FROM ivoa.ObsCore WHERE "
                 "1=INTERSECTS(s_region,CIRCLE('ICRS',319.113,-28.49888,0.001)) AND obs_collection='VHS'", OBS)
    assert len(sources) < 4000 and len(frames) < 200
    frames = frames[frames.dataproduct_type == 'image'].sort_values(['filter', 'dp_id'])
    assert len(frames) == 9
    return sources, frames


def cutout(record):
    dest = SCR / (record.dp_id[-3:] + '.fits')
    if not dest.exists():
        response = requests.get(SODA, params={'ID': record.obs_publisher_did, 'CIRCLE': REGION},
                                timeout=(12, 150))
        response.raise_for_status()
        assert response.content.startswith(b'SIMPLE') and len(response.content) < 8_000_000
        with fits.open(io.BytesIO(response.content)) as h:
            assert h[1].data.ndim == 2 and abs(h[1].header['MJD-OBS'] - record.t_min) < .001
        dest.write_bytes(response.content)
        time.sleep(2.)
    return dest


def comparison():
    for tag, cat, cols in [
            ('tmass', 'II/246/out', 'RAJ2000,DEJ2000,2MASS,Jmag,e_Jmag,Kmag,e_Kmag,Qflg,Cflg'),
            ('gaia', 'I/355/gaiadr3', 'Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,BP-RP,RUWE')]:
        p = SCR / (tag + '.tsv')
        if not p.exists():
            r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',
                             params={'-source': cat, '-c': '319.113 -28.49888', '-c.rs': 200,
                                     '-out.max': 1000, '-out': cols}, timeout=(12, 50))
            r.raise_for_status()
            p.write_bytes(r.content)
    def read(tag):
        source = (SCR / (tag + '.tsv')).read_text(encoding='utf-8')
        lines = [line for line in source.splitlines() if line.strip() and not line.startswith('#')]
        return pd.read_csv(io.StringIO('\n'.join(lines[:1] + lines[3:])), sep='\t', skipinitialspace=True)
    return read('tmass'), read('gaia')


def run():
    catalog, frames = catalogues()
    comparison()
    rows = []
    for r in frames.itertuples():
        p = cutout(r)
        rows.append(dict(dp_id=r.dp_id, proposal=r.proposal_id, band=r.filter, mjd=r.t_min,
                         kind='paw' if r.dataproduct_subtype == 'pawprint' else 'tile',
                         fwhm_arcsec=r.s_resolution, bytes=p.stat().st_size,
                         sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    pd.DataFrame(rows).to_csv(ROOT / 'vista_index.csv', index=False)
    print(len(catalog), 'catalogue entries and', len(rows), 'images')


if __name__ == '__main__':
    run()
