"""Fetch pre-event optical and infrared cones. Save only the matched sample."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import time

from astropy.coordinates import SkyCoord
from astropy.table import Table
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
RA, DEC = 295.140724, 44.722616
G = 'source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe'
W = 'designation,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,ext_flg,nb,cc_flags'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
IRSA = 'https://irsa.ipac.caltech.edu/TAP/sync'
GATOR = 'https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query'


def download(name, url, params, prefix):
    path = SCR/name
    if not path.exists():
        response = requests.get(url, params=params, timeout=(15, 90))
        response.raise_for_status()
        if not response.content.lower().startswith(prefix):
            raise ValueError(f'{name} invalid header: {response.text[:100]}')
        path.write_bytes(response.content)
    return path


def fetch(gaia, radius):
    size = radius if gaia else radius + .002
    title, cols, tab, where, service = (('gaia', G, 'gaiadr3.gaia_source',
                                        ' and phot_g_mean_mag<19.5', GAIA) if gaia else
                                       ('wise', W, 'allwise_p3as_psd', '', IRSA))
    query = (f"select {cols} from {tab} where contains(point('ICRS',ra,dec),"
             f"circle('ICRS',{RA},{DEC},{size:.4f}))=1{where}")
    endpoint = dict(REQUEST='doQuery', FORMAT='csv', LANG='ADQL', QUERY=query, MAXREC=500000)
    tag = f'{title}_{radius}'
    for attempt in range(4):
        try:
            if gaia or (SCR/(tag+'.csv')).exists() or (attempt % 2 == 0 and not (SCR/(tag+'.tbl')).exists()):
                file = download(tag+'.csv', service, endpoint, cols.split(',')[0].encode())
                data = pd.read_csv(file, dtype={'cc_flags':str})
                data.columns = data.columns.str.lower()
            else:
                params = dict(catalog=tab, spatial='cone', objstr=f'{RA} {DEC}', radius=3600*size,
                              radunits='arcsec', outfmt=1, selcols=cols)
                file = download(tag+'.tbl', GATOR, params, b'\\')
                data = Table.read(file, format='ascii.ipac').to_pandas()
            assert 0 < len(data) < 500000
            print(file.name, len(data), flush=True)
            return data, dict(name=file.name, rows=len(data), sha256=sha256(file.read_bytes()).hexdigest())
        except (requests.RequestException, ValueError) as err:
            print(tag, str(err)[:160], flush=True)
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def prepare(g, w, outer=False):
    center = SkyCoord(RA, DEC, unit='deg')
    g = g.copy()
    g['offset'] = center.separation(SkyCoord(g.ra, g.dec, unit='deg')).arcsec
    target = g.loc[g.offset.idxmin()]
    assert target.offset < 1 and target.phot_g_mean_mag < 18.3
    g['target'] = g.index == target.name
    g['dcolor'] = g.bp_rp - target.bp_rp
    g['dg'] = g.phot_g_mean_mag - target.phot_g_mean_mag
    g['distance'] = np.sqrt((g.dcolor/.1)**2+(g.dg/.6)**2+((g.parallax-target.parallax)/.3)**2)
    g = g[g.target | ((g.offset >= 15) & (g.dg.abs() <= 1.2) & (g.dcolor.abs() <= .20)
                      & g.parallax.between(-.4,.8) & (g.ruwe < 1.4))].copy()
    ra = g.ra-5.5*g.pmra.fillna(0)/(3600000*np.cos(np.deg2rad(g.dec)))
    dec = g.dec-5.5*g.pmdec.fillna(0)/3600000
    j, sep, _ = SkyCoord(ra, dec, unit='deg').match_to_catalog_sky(SkyCoord(w.ra, w.dec, unit='deg'))
    g['sep'] = sep.arcsec
    for col in W.split(','):
        if col not in ('ra', 'dec'):
            g[col] = w[col].to_numpy()[j]
    good = ((g.ext_flg == 0) & (g.nb == 1)
            & g.w1sigmpro.between(0, .1, inclusive='neither')
            & g.w2sigmpro.between(0, .1, inclusive='neither'))
    g['clean'] = good & (g.cc_flags.str[:2] == '00')
    if outer:
        infrared = SkyCoord(w.ra.to_numpy()[j], w.dec.to_numpy()[j], unit='deg')
        outside = (g.offset >= .41*3600) & (center.separation(infrared).deg > .402)
        allowed = good & g.cc_flags.str[:2].isin(['00', 'hh']) & outside & (g.dcolor.abs() <= .05)
        g = g[g.target | ((g.sep <= 1.5) & allowed)]
        g = g.sort_values(['sep', 'source_id']).drop_duplicates('designation')
    else:
        g = g[g.target | ((g.sep <= 1.5) & g.clean)]
    g = g.sort_values(['target','distance','source_id'], ascending=[False, True, True])
    assert g.target.sum() == 1
    print('Matched peers', len(g)-1, 'unique', g.iloc[1:].designation.nunique())
    if not outer:
        g = g.iloc[:101]
    return g[['source_id','target','offset','phot_g_mean_mag','bp_rp','parallax',
                         'parallax_error','ruwe','distance','designation','sep','cc_flags','nb',
                         'ext_flg','w1mpro','w2mpro','w1sigmpro','w2sigmpro','clean']]


def main():
    SCR.mkdir(exist_ok=True)
    records = []
    for radius in (.4, .8):
        with ThreadPoolExecutor(max_workers=2) as pool:
            (g, a), (w, b) = pool.map(lambda x: fetch(x, radius), (True,False))
        records.extend([a,b])
        result = prepare(g, w)
        if len(result) >= 41:
            break
    assert len(result) > 20
    print(result.head(2).to_string(index=False))
    result.to_csv(ROOT/'peers.csv', index=False, float_format='%.10g')
    pd.DataFrame(records).to_csv(ROOT/'sources.csv', index=False)


if __name__ == '__main__':
    main()
