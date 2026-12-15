"""Use independent Gaia astrometry for the bright unTimely tile sample."""
import io
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from motion_data import ROOT, SCR, positions


def match(stars):
    service = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
    columns = 'Source,RA_ICRS,DE_ICRS,Plx,pmRA,pmDE,e_pmRA,e_pmDE,RUWE,BP-RP,Gmag,NSS'
    query = {'-source': 'I/355/gaiadr3', '-out': columns, '-c': '318.857783 -28.774444',
             '-c.rd': 1.14, 'Gmag': '<16', '-out.max': 'unlimited'}
    p = SCR / 'gaia_tile.tsv'
    if not p.exists():
        response = requests.get(service, params=query, timeout=(15, 100))
        response.raise_for_status()
        assert b'#INFO\tError=' not in response.content
        p.write_bytes(response.content)
    lines = [line for line in p.read_text(encoding='utf-8').splitlines() if line.strip() and not line.startswith('#')]
    rows = [lines[0]] + [line for line in lines[1:] if line.split('\t',1)[0].strip().isdigit()]
    data = pd.read_csv(io.StringIO('\n'.join(rows)), sep='\t', dtype=str).apply(lambda s: s.str.strip())
    for col in data.columns:
        if col != 'Source':
            data[col] = pd.to_numeric(data[col], errors='coerce')
    ref = SkyCoord(stars.ra, stars.dec, unit='deg')
    coords = SkyCoord(data.RA_ICRS, data.DE_ICRS, unit='deg')
    idx, dist, _ = coords.match_to_catalog_sky(ref)
    data['name'] = stars.index.to_numpy()[idx]
    data['_r'] = dist.arcsec
    data = data.rename(columns={'RA_ICRS':'ra', 'DE_ICRS':'dec', 'Plx':'parallax', 'pmRA':'pmra', 'pmDE':'pmdec'})
    data['ref_epoch'] = 2016.
    return data


def run():
    raw = pd.read_csv(SCR / 'tile_stars.csv')
    tests = pd.read_csv(ROOT / 'tile_tests.csv')
    selected = tests[(tests.selection == 'factor2') & (tests.field == 'flux')].copy()
    u = raw[(raw.band == 2) & raw.name.isin(selected.name)]
    ref = u[u.epoch == 6].set_index('name').sort_index()
    gaia = match(ref)
    good = gaia[(gaia._r < 1.) & (gaia.RUWE < 1.4) & (gaia.NSS == 0) & (gaia.e_pmRA < .5)
                & (gaia.e_pmDE < .5) & (gaia.Gmag < 16) & gaia.parallax.notna()].copy()
    good = good[~good.name.duplicated(keep=False)].set_index('name').sort_index()
    assert good.Source.is_unique and '6790307118467895040' in good.Source.values
    visits = pd.read_csv(ROOT / 'independent_epochs.csv').query('objid == 4361 and band == 2').set_index('epoch')
    rows = []
    for epoch, v in visits.iterrows():
        x = u[u.epoch == epoch].set_index('name').loc[good.index]
        position = positions(good, v.mjd)
        err = (x[['ra','dec']].to_numpy() - position) * 3.6e6
        err[:, 0] *= np.cos(np.radians(position[:,1]))
        for i, name in enumerate(good.index):
            rows.append(dict(name=name, epoch=epoch, east_mas=err[i,0], north_mas=err[i,1]))
    good.join(selected.set_index('name')[['distance','neighbour_ratio','w2','w1_w2']]).reset_index().to_csv(
        ROOT / 'w2_stars.csv', index=False, float_format='%.13g')
    pd.DataFrame(rows).to_csv(ROOT / 'w2_offsets.csv', index=False, float_format='%.8g')
    print(len(good), 'of', len(selected), 'objects accepted')
    print(good[['BP-RP','Gmag','pmra','pmdec','RUWE']].describe())


if __name__ == '__main__':
    run()
