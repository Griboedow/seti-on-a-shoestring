"""Check the same sky direction in the independent Pan-STARRS1 stacks."""
import hashlib
import time
import requests
import pandas as pd
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
from vista_data import ROOT, SCR, comparison
from vista_fit import weights, xy_grid, psf, scatter, ANGLE, TARGET, NEIGHBOUR


def fetch():
    p = SCR / 'ps1wide.csv'
    if not p.exists():
        cols = ['objID','raMean','decMean','epochMean','nDetections'] + [
            b + k for b in 'grizy' for k in ['MeanPSFMag','MeanPSFMagErr','MeanKronMag','MeanPSFMagNpt']]
        r = requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv',
                         params={'ra': 319.113, 'dec': -28.49888, 'radius': .046, 'nDetections.gte': 5,
                                 'columns': '[' + ','.join(cols) + ']'}, timeout=(12, 45))
        r.raise_for_status()
        p.write_bytes(r.content)
    base = 'https://ps1images.stsci.edu/cgi-bin/'
    names = SCR / 'ps1_im.raw'
    if not names.exists():
        r = requests.get(base + 'ps1filenames.py', params=dict(ra=319.113, dec=-28.49888,
                         filters='grizy', type='stack'), timeout=(12, 60))
        r.raise_for_status()
        names.write_bytes(r.content)
    files = pd.read_csv(names, sep=r'\s+')
    for z in files.itertuples():
        dst = SCR / ('ps1-' + z.filter + '.fits')
        if dst.exists():
            continue
        r = requests.get(base + 'fitscut.cgi', params=dict(ra=319.113, dec=-28.49888, size=900,
                         format='fits', red=z.filename), timeout=(12, 75))
        r.raise_for_status()
        assert r.content.startswith(b'SIMPLE')
        dst.write_bytes(r.content)
        time.sleep(2.)
    return pd.read_csv(p), files


def fit_star(img, nominal):
    x, y = xy_grid(nominal, 9)
    d = img[y, x].astype(float)
    if not np.isfinite(d).all():
        return None
    d = (d - np.median(d)) / (np.max(d) - np.median(d))
    def fun(t):
        profile = psf(x - nominal[0] - t[0], y - nominal[1] - t[1], t[4])
        return (d - t[2] * profile - t[3]).ravel()
    res = least_squares(fun, [0., 0., 1., 0., 5.], bounds=([-3., -3., .2, -.5, 2.], [3., 3., 2., .5, 11.]),
                        loss='soft_l1', f_scale=.05)
    if np.max(abs(res.x[:2])) >= 2.8:
        return None
    return nominal + res.x[:2], res.x[-1]


def run():
    cat, files = fetch()
    _, g = comparison()
    g = g.dropna(subset=['pmRA', 'pmDE']).copy()
    dt = (cat.epochMean.median() - 57388.5) / 365.25
    g['a'] = g.RA_ICRS + dt * g.pmRA / 3.6e6 / np.cos(np.radians(g.DE_ICRS))
    g['d'] = g.DE_ICRS + dt * g.pmDE / 3.6e6
    idx, sep, _ = SkyCoord(g.a, g.d, unit='deg').match_to_catalog_sky(SkyCoord(cat.raMean, cat.decMean, unit='deg'))
    m = g.reset_index(drop=True).join(cat.iloc[idx].reset_index(drop=True))
    m = m[(sep.arcsec < .8) & (m.nDetections >= 7)].copy()
    rows = []
    for rec in files.itertuples():
        band = rec.filter
        p = SCR / ('ps1-' + band + '.fits')
        image, header = fits.getdata(p, header=True)
        w = WCS(header).celestial
        date = header['MJD-OBS']
        mag = m[band + 'MeanPSFMag']
        use = (mag.between(14., 20.) & (m[band + 'MeanPSFMagErr'] < .08) &
               (m[band + 'MeanPSFMagNpt'] >= 3) & (m.Source != TARGET))
        ref = []
        for i, t in m.loc[use].iterrows():
            pos = w.all_world2pix([[t.a, t.d]], 0)[0]
            if np.min(np.r_[pos, 899 - pos]) < 22:
                continue
            fit = fit_star(image, pos)
            if fit is not None:
                found, width = fit
                ref.append([*found, *(found - pos), width, mag.loc[i]])
        x = np.asarray(ref)
        assert len(x) >= 5
        fw = np.median(x[:, 4])
        offset = np.median(x[:, 2:4], axis=0)
        b = m[m.Source == TARGET].iloc[0]
        star, near = w.all_world2pix([[b.a, b.d], NEIGHBOUR], 0) + offset
        for method in ['radial', 'cubic']:
            def amp(pos, centre=None):
                col, row, wt = weights(pos, fw, centre, radius=8.5, method=method)
                return wt @ image[row, col].astype(float)
            scales = np.array([amp(r[:2]) * 10**(.4 * (r[-1] - 20)) for r in x])
            norm = np.median(scales)
            out = []
            for a in ANGLE:
                rot = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
                out.append(amp(star + (near - star) @ rot, star) / norm)
            out = np.asarray(out)
            assert np.isfinite(out).all()
            rows.append(dict(band=band, method=method, filename=rec.filename, mjd_header=date,
                             fwhm_arcsec=fw * .25, n_cal=len(ref), scale_mad=scatter(scales) / norm,
                             amp_20_AB=out[0], ring_median=np.median(out), ring_mad=scatter(out),
                             rank=int((out >= out[0]).sum()), highest_angle=6*np.argmax(out),
                             sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    d = pd.DataFrame(rows)
    d.to_csv(ROOT / 'optical.csv', index=False, float_format='%.8g')
    print(d.drop(columns=['filename','sha256']).round(4).to_string(index=False))


if __name__ == '__main__':
    run()
