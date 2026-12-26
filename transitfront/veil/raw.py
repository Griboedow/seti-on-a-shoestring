"""Re-query the early KIC halo with the same target using public archive APIs."""
import argparse
import hashlib
import io
import time
import zipfile

from astropy.io import fits
from astropy.table import Table
import numpy as np
import pandas as pd
import requests

from archive import ROOT, SCR, FMT

GAIA = 'https://gea.esac.esa.int/data-server/data'
ID = '2079858258356163200'
IRSA = 'https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query'
RA, DEC = 295.140724, 44.722616
COLS = ('ra,dec,mjd,w1mpro,w1sigmpro,w1rchi2,w2mpro,w2sigmpro,w2rchi2,'
        'cc_flags,moon_masked,sso_flg,qual_frame,scan_id,frame_num')
BASE = SCR/'direct'
FIRST = (ID, RA, DEC, 58119., 'direct', 24)
SECOND = ('2080526417828081792', 296.364264, 46.804226, 58484., 'giant', 12)
BASELINE = FIRST[3]
LABEL = FIRST[4]
CONTROLS = FIRST[5]


def use(target):
    global ID, RA, DEC, BASELINE, LABEL, CONTROLS, BASE
    ID, RA, DEC, BASELINE, LABEL, CONTROLS = target
    BASE = SCR/LABEL


def fetch(name, endpoint, query):
    path = BASE/name
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        for trial, wait in enumerate((1.5, 6., 18.)):
            time.sleep(wait)
            try:
                response = requests.get(endpoint, params=query, timeout=(15, 75))
                response.raise_for_status()
                break
            except requests.RequestException:
                if trial == 2:
                    raise
        data = response.content
        if data.startswith(b'PK' if name.endswith('.zip') else b'\\'):
            path.write_bytes(data)
        else:
            raise ValueError(f'Bad response for {name} {data[:90]}')
    return path


def gaia():
    params = dict(VALID_DATA='false', ID=ID, RELEASE='Gaia DR4', DATA_STRUCTURE='DATAMODEL_GAIA',
                  FORMAT='fits', RETRIEVAL_TYPE='EPOCH_PHOTOMETRY', USE_ZIP_ALWAYS='true')
    path = fetch('gaia.zip', GAIA, params)
    with zipfile.ZipFile(path) as z:
        with fits.open(io.BytesIO(z.read(z.namelist()[0]))) as f:
            d = f[1].data
            assert np.all(d['source_id'] == int(ID))
            print('epochs', len(d), d.names, flush=True)
            flags = np.stack(d['phot_ccd_proc_flags']).astype(int)
            ccd = np.sum((flags[:, 1:10] & 298) == 0, axis=1)
            t = np.asarray(d['g_obs_time'], float)+55197.
            flux, err = (np.asarray(d[k], float) for k in ('g_flux', 'g_flux_error'))
            ok = np.isfinite(t+flux+err) & (flux > 0) & (err > 0) & (ccd >= 5)
            ok &= (np.asarray(d['transit_acq_flags'], int) & 15) == 0
            mag = -2.5*np.log10(flux[ok])
            output = dict(mjd=t[ok], g=mag-np.median(mag[t[ok] < BASELINE]))
            for ix, band in enumerate(('bp', 'rp')):
                intensity = np.asarray(d[band+'_flux'], float)
                valid = ok & ((flags[:, 10+ix] & 298) == 0) & np.isfinite(intensity) & (intensity > 0)
                color = np.full(len(t), np.nan)
                color[valid] = -2.5*np.log10(intensity[valid])
                color -= np.nanmedian(color[t < BASELINE])
                output[band] = color[ok]
            return pd.DataFrame(output).sort_values('mjd')


def distance(d, ra, dec):
    return 3600.*np.hypot((d.ra-ra)*np.cos(np.radians(dec)), d.dec-dec)


def cone(name, catalog, columns, ra, dec, radius):
    params = dict(catalog=catalog, spatial='cone', objstr=f'{ra:.8f} {dec:+.8f}', radius=radius,
                  radunits='arcsec', outfmt=1, selcols=columns)
    path = fetch(name, IRSA, params)
    return Table.read(path, format='ascii.ipac').to_pandas()


def field():
    cols = 'ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,cc_flags,ext_flg,nb,designation'
    data = cone('allwise.tbl', 'allwise_p3as_psd', cols, RA, DEC, 360)
    data['radius'] = distance(data, RA, DEC)
    clean = data[(data.ext_flg == 0) & (data.nb == 1) & (data.cc_flags.str[:2] == '00') &
                 data.w1sigmpro.between(0., .1, inclusive='neither') &
                 data.w2sigmpro.between(0., .1, inclusive='neither')].copy()
    target = data[data.radius <= 2.5].nsmallest(1, 'radius')
    if len(target) == 0:
        raise ValueError('No AllWISE target')
    clean['mismatch'] = abs(clean.w1mpro-target.w1mpro.iat[0])
    clean['rank'] = clean.radius+100*clean.mismatch
    comp = clean[(clean.radius >= 15) & (clean.mismatch <= 1.5)].nsmallest(CONTROLS, 'rank')
    return comp.reset_index(drop=True)


def visit(index=0, ra=None, dec=None):
    if index == 0:
        ra, dec = RA, DEC
    frame = cone(f'ir{index:02}.tbl', 'neowiser_p1bs_psd', COLS, ra, dec, 2.5)
    return frame[distance(frame, ra, dec) <= 2.5].sort_values(['mjd', 'scan_id', 'frame_num']).copy()


def signature(file, rows):
    raw = (BASE/file).read_bytes()
    if file.endswith('.zip'):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            data = z.read(z.namelist()[0])
        # Ignore regenerated FITS archive metadata, verify the binary table only.
        with fits.open(io.BytesIO(data)) as h:
            info = h[1].fileinfo()
            normalized = data[info['datLoc']:info['datLoc']+info['datSpan']]
    else:
        normalized = b'\n'.join(sorted(line.strip() for line in raw.splitlines()
                                          if line and not line.startswith((b'\\', b'|'))))
    return dict(name=file, rows=rows, sha256=hashlib.sha256(normalized).hexdigest())


def gather():
    g = gaia()
    records = [signature('gaia.zip', len(g))]
    comp = field()
    records.append(signature('allwise.tbl', len(comp)))
    stars = [(0, RA, DEC)]+[(s.Index+1, s.ra, s.dec) for s in comp.itertuples()]
    failed = []
    for i, ra, dec in stars:
        try:
            n = len(visit(i, ra, dec))
        except (requests.RequestException, ValueError) as exc:
            print(i, str(exc)[:65], flush=True)
            failed.append(i)
            continue
        records.append(signature(f'ir{i:02}.tbl', n))
        print(i, n, flush=True)
    if failed:
        raise IOError(f'Rerun to fetch missing positions {failed}')
    manifest = ROOT/f'{LABEL}_files.csv'
    fresh = pd.DataFrame(records)
    if manifest.exists():
        pd.testing.assert_frame_equal(pd.read_csv(manifest), fresh)
    else:
        fresh.to_csv(manifest, index=False)
    keep = ['designation', 'ra', 'dec', 'w1mpro', 'w2mpro', 'radius', 'mismatch']
    comp[keep].to_csv(ROOT/f'{LABEL}_field.csv', index_label='index', float_format=FMT)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--second', action='store_true')
    parser.add_argument('--gaia-only', action='store_true')
    args = parser.parse_args()
    use(SECOND if args.second else FIRST)
    if args.gaia_only:
        print(gaia().agg(['count', 'min', 'max']))
    else:
        gather()
