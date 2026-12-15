"""Sky-rotated multiband controls around stars of similar near-infrared brightness."""
import time
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from vista_data import ROOT, SCR, catalogues
from vista_fit import NEIGHBOUR, TARGET, ANGLE, scatter, weights, direction
from vista_field import bright_stars, control_data
from optical import fit_star

STAMPS = SCR / 'ps1'
STAMPS.mkdir(exist_ok=True)
BASE = 'https://ps1images.stsci.edu/cgi-bin/'


def controls():
    d = pd.read_csv(ROOT / 'vista_bright.csv')
    return bright_stars().loc[lambda t: t.Source.isin(d.gaia)].sort_values('Source')


def fetch():
    session = requests.Session()
    targets = controls()
    for r in targets.itertuples():
        if r.Source == TARGET:
            continue
        p = STAMPS / (str(r.Source) + '.txt')
        if not p.exists():
            resp = session.get(BASE + 'ps1filenames.py', params=dict(ra=r.ra14, dec=r.dec14,
                               filters='grizy', type='stack'), timeout=(12, 60))
            resp.raise_for_status()
            p.write_bytes(resp.content)
            time.sleep(2.)
        src = pd.read_csv(p, sep=r'\s+').sort_values(['badflag', 'filename']).drop_duplicates('filter')
        for s in src.itertuples():
            dest = STAMPS / f'{r.Source}-{s.filter}.fits'
            if dest.exists():
                continue
            for attempt in range(3):
                try:
                    resp = session.get(BASE + 'fitscut.cgi', params=dict(ra=r.ra14, dec=r.dec14, size=144,
                                       format='fits', red=s.filename), timeout=(12, 75))
                    resp.raise_for_status()
                    assert resp.content.startswith(b'SIMPLE') and len(resp.content) < 400000
                    dest.write_bytes(resp.content)
                    break
                except requests.RequestException:
                    if attempt == 2:
                        raise
                    time.sleep(30.)
            time.sleep(2.)
        print(r.Source, 'total stamps', len(list(STAMPS.glob('*.fits'))), flush=True)


def rings(d):
    ps1 = pd.read_csv(ROOT / 'optical.csv').query("method=='radial'").set_index('band')
    dt = (pd.read_csv(SCR / 'ps1wide.csv').epochMean.median() - 57388.5) / 365.25
    star = d[d.Source == TARGET].iloc[0]
    def coord(t):
        return np.array([t.RA_ICRS + dt * t.pmRA / 3.6e6 / np.cos(np.radians(t.DE_ICRS)),
                         t.DE_ICRS + dt * t.pmDE / 3.6e6])
    dv = (NEIGHBOUR - coord(star)) * [np.cos(np.radians(star.DE_ICRS)) * 3600., 3600.]
    out = []
    for r in d.itertuples():
        for band in 'grizy':
            src = SCR / f'ps1-{band}.fits' if r.Source == TARGET else STAMPS / f'{r.Source}-{band}.fits'
            if not src.exists():
                continue
            image, header = fits.getdata(src, header=True)
            w = WCS(header).celestial
            nominal = w.all_world2pix([coord(r)], 0)[0]
            if np.min(np.r_[nominal, np.array(image.shape)[::-1] - nominal]) < 35:
                continue
            info = fit_star(image, nominal)
            if not info:
                continue
            center, _ = info
            inverse = np.linalg.inv(direction(w, center))
            z = []
            for a in ANGLE:
                rot = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
                pt = center + dv @ rot @ inverse
                x, y, wt = weights(pt, ps1.loc[band].fwhm_arcsec / .25, center, radius=8.5)
                z.append(wt @ image[y, x].astype(float))
            z = np.asarray(z)
            if not np.isfinite(z).all() or scatter(z) <= 0.:
                continue
            vals = (z - np.median(z)) / scatter(z)
            for i, val in enumerate(vals):
                out.append(dict(gaia=r.Source, band=band, angle=6*i, score=val))
    return pd.DataFrame(out)


def run():
    d = controls()
    _, records = catalogues()
    tables = [rings(d)] + [control_data(r, d, True) for r in records[records.dataproduct_subtype.isna()].itertuples()]
    m = pd.concat(tables, ignore_index=True)
    m['capped'] = m.score.clip(-3, 3)
    tall = m.pivot(index=['gaia', 'angle'], columns='band', values='capped')
    tall = tall.reset_index()
    tall.to_csv(ROOT / 'joint_angles.csv', index=False, float_format='%.7g')
    scores = []
    for name, bands in [('all', list('grizy') + ['Y', 'J', 'Ks']), ('ps1', list('grizy')),
                        ('vista', ['Y', 'J', 'Ks']), ('red', list('izy') + ['Y', 'J', 'Ks'])]:
        h = tall.dropna(subset=bands).copy()
        h['joint'] = h[bands].mean(axis=1)
        h['local_rank'] = h.groupby('gaia').joint.rank(method='max', ascending=False)
        at = h[(h.gaia == TARGET) & (h.angle == 0)].iloc[0]
        controls_only = h[h.gaia != TARGET]
        q = controls_only[controls_only.angle == 0]
        peaks = controls_only.groupby('gaia').joint.max()
        scores.append(dict(selection=name, score=at.joint, angular_rank=at.local_rank,
                           n_ctrl=len(q), same_angle_ge=int((q.joint >= at.joint).sum()),
                           n_all=len(controls_only), all_angles_ge=int((controls_only.joint >= at.joint).sum()),
                           any_per_star_ge=int((peaks >= at.joint).sum())))
    table = pd.DataFrame(scores)
    table.to_csv(ROOT / 'joint_scores.csv', index=False, float_format='%.8g')
    print(tall[(tall.gaia == TARGET) & (tall.angle == 0)].to_string(index=False))
    print(table.round(3).to_string(index=False))


if __name__ == '__main__':
    fetch()
    run()
