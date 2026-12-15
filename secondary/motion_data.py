"""Reconcile DR10 light curves and per-pass unTimely centroid fits."""
from pathlib import Path
import hashlib
import time
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.time import Time
from astropy.io import fits
from vista_data import ROOT, SCR

BRICK = 'https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/318/tractor-3189m285.fits'
SHA = 'b332be78705eab70aaeee75eb8fcc0123abd4b2d04d7fe537309abf1e88b0b32'
ARCHIVE = 'https://portal.nersc.gov/cfs/cosmo/data/unwise/neo7/untimely-catalog/318/3188m288/'
B = 4361
N = 4365


def file(session, url, dest, cap):
    if not dest.exists():
        for i in range(3):
            try:
                with session.get(url, stream=True, timeout=(15, 110)) as response:
                    response.raise_for_status()
                    body = response.raw.read(cap)
                    assert len(body) < cap
                    if 'Content-Length' in response.headers:
                        assert len(body) == int(response.headers['Content-Length'])
                    dest.write_bytes(body)
                time.sleep(2.)
                break
            except requests.RequestException:
                if i == 2:
                    raise
                time.sleep(16.)
    return hashlib.sha256(dest.read_bytes()).hexdigest()


def legacy(session):
    path = SCR / 'tractor.fits'
    assert file(session, BRICK, path, 18000000) == SHA
    with fits.open(path) as h:
        assert h[0].header['LEGPIPEV'] == 'DR10.0.1'
        data = h[1].data
        mask = ((data['type'] == 'PSF') & (data['ref_id'] > 0) & (data['flux_w1'] > 750) &
                (data['flux_w1'] < 20000) & (data['fracflux_w1'] < .03) &
                (data['fracflux_w2'] < .03) & (data['objid'] != B))
        keep = mask | np.isin(data['objid'], [B, N])
        selected = data[keep].copy()
    assert int(selected['ref_id'][selected['objid'] == B][0]) == 6790307118467895040
    assert set(selected['wise_coadd_id']) == {'3188m288'}
    rows = []
    for r in selected:
        for band in [1, 2]:
            key = '_w' + str(band)
            for idx, ep in enumerate(r['lc_epoch_index' + key]):
                if ep < 0:
                    continue
                rows.append(dict(objid=int(r['objid']), gaia=int(r['ref_id']), band=band, epoch=int(ep),
                            ra=r['ra'], dec=r['dec'], ref_epoch=r['ref_epoch'], pmra=r['pmra'], pmdec=r['pmdec'],
                            parallax=r['parallax'], mjd=r['lc_mjd' + key][idx], flux=r['lc_flux' + key][idx],
                            ivar=r['lc_flux_ivar' + key][idx], fracflux=r['lc_fracflux' + key][idx],
                            chi2=r['lc_rchisq' + key][idx], nobs=int(r['lc_nobs' + key][idx])))
    table = pd.DataFrame(rows)
    assert not table.duplicated(['objid', 'band', 'epoch']).any()
    table.to_csv(ROOT / 'legacy_epochs.csv', index=False, float_format='%.13g')
    return table


def positions(catalogue, mjd):
    angle, dec = np.radians(catalogue.ra.to_numpy()), np.radians(catalogue.dec.to_numpy())
    tc = Time(mjd, format='mjd', scale='utc')
    xyz = get_body_barycentric('earth', tc).xyz.to_value('au')
    px = -np.sin(angle) * xyz[0] + np.cos(angle) * xyz[1]
    py = -np.cos(angle)*np.sin(dec)*xyz[0] - np.sin(angle)*np.sin(dec)*xyz[1] + np.cos(dec)*xyz[2]
    dt = tc.jyear - catalogue.ref_epoch.to_numpy()
    shift = dt[:, None] * catalogue[['pmra', 'pmdec']].to_numpy() - np.column_stack([px, py]) * catalogue.parallax.to_numpy()[:, None]
    ra = catalogue.ra.to_numpy() + shift[:, 0] / (3.6e6 * np.cos(dec))
    de = catalogue.dec.to_numpy() + shift[:, 1] / 3.6e6
    return np.column_stack([ra, de])


def match(raw, stars):
    mjd = float(np.median(raw['mjdmean']))
    assert abs(mjd - np.median(stars.mjd)) < 5
    loc = positions(stars, mjd)
    sky = SkyCoord(loc[:, 0], loc[:, 1], unit='deg')
    ref = SkyCoord(raw['ra'], raw['dec'], unit='deg')
    jj, dist, _ = sky.match_to_catalog_sky(ref)
    _, second, _ = sky.match_to_catalog_sky(ref, nthneighbor=2)
    z = []
    for j, t in enumerate(stars.itertuples()):
        best = raw[jj[j]]
        east = (best['ra'] - loc[j, 0]) * np.cos(np.radians(t.dec)) * 3600.
        north = (best['dec'] - loc[j, 1]) * 3600.
        z.append(dict(objid=t.objid, band=t.band, epoch=t.epoch, mjd=mjd,
                      forward=bool(best['forward']), near=dist.arcsec[j], second=second.arcsec[j],
                      east=east, north=north, exp_ra=loc[j, 0], exp_dec=loc[j, 1],
                      ra=best['ra'], dec=best['dec'], flux=best['flux'], dflux=best['dflux'],
                      qf=best['qf'], fracflux=best['fracflux'], rchi2=best['rchi2'], nm=int(best['nm']),
                      primary=bool(best['primary']), flags_info=int(best['flags_info']),
                      flags_unwise=int(best['flags_unwise']), fwhm=best['fwhm']))
    return z


def run():
    s = requests.Session()
    leg = legacy(s)
    out, meta = [], []
    for (band, epoch), stars in leg[leg.objid != N].groupby(['band', 'epoch']):
        name = f'3188m288_w{band}_e{epoch:03d}.cat.fits.gz'
        p = SCR / name
        if sum(r['size'] for r in meta) > 176_000_000:
            raise RuntimeError('unTimely network cap')
        sha = file(s, ARCHIVE + name, p, 10000000)
        with fits.open(p) as h:
            raw = h[1].data
            assert (raw['epoch'] == epoch).all() and (raw['band'] == band).all()
            out.extend(match(raw, stars))
        meta.append(dict(file=name, size=p.stat().st_size, sha256=sha))
        print(name, p.stat().st_size, 'bytes', flush=True)
    pd.DataFrame(out).to_csv(ROOT / 'independent_epochs.csv', index=False, float_format='%.13g')
    pd.DataFrame(meta).to_csv(ROOT / 'epoch_inputs.csv', index=False)


if __name__ == '__main__':
    run()
