"""Repeat the control fit, then test differential positions and flux recovery."""
import json
import sys
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import spline_filter
from scipy.optimize import least_squares
from forecast import thermal
from spx_data import ROOT, SPX, ID, file_for
from stellar import target
from vista_fit import NEIGHBOUR

sys.path.insert(0, str(ROOT.parent / 'colour'))
import photometry as common

# Override only the path resolver in this process. No control file is changed.
common.file_for = file_for
OLD = np.array([319.11290744, -28.498825351])
CACHE = SPX / 'measurements'
CACHE.mkdir(exist_ok=True)


def primary():
    a = pd.read_csv(ROOT.parent / 'companion' / 'astrometry.csv', dtype={'Source': str})
    p = a[a.Source != ID].iloc[0].copy()
    p['Ksmag'] = 7.345
    return p


def stamp(r, t, path=None):
    with fits.open(file_for(r) if path is None else path) as h:
        hdr = h['IMAGE'].header
        tc = Time(hdr['MJD-AVG'], format='mjd', scale='utc')
        w = WCS(hdr, h).celestial
        coord = common.position(t, tc)
        loc = np.vstack([coord, OLD, NEIGHBOUR]) if path is None else np.array([coord])
        px = w.all_world2pix(loc, 0)
        x, y = px[0]
        sky = w.all_pix2world([[x + 1, y], [x, y + 1]], 0) - coord
        sky[:, 0] = (sky[:, 0] + 180.) % 360. - 180.
        jac = sky * [3600 * np.cos(np.radians(coord[1])), 3600.]
        factor = abs(np.linalg.det(jac)) * (np.pi / 648000.)**2 * 1.e9
        e = h['EPSF'].data
        j = np.argmin((e['XCENTER'] - (x + 1 - hdr['CRPIX1A']))**2 +
                      (e['YCENTER'] - (y + 1 - hdr['CRPIX2A']))**2)
        kernel = spline_filter(e['EPSF'][j].astype(float), order=3)
        yy, xx = np.indices(h['IMAGE'].data.shape)
        crop = np.hypot(xx - x, yy - y) <= 3.55
        d = h['IMAGE'].data[crop].astype(float) * factor
        v = h['VARIANCE'].data[crop].astype(float) * factor**2
        flags = h['FLAGS'].data[crop].astype('i8')
        use = np.isfinite(d) & np.isfinite(v) & (v > 0) & ((flags & ~(1 << 21)) == 0)
        xy = np.array([xx[crop] - x, yy[crop] - y])[:, use]
    return xy, kernel, d[use], np.sqrt(v[use]), jac, px - px[0]


def refit(xy, profile, flux, noise, fixed=None):
    scene = np.array([np.ones(len(flux)), xy[0], xy[1]]).T
    origin = np.zeros(2) if fixed is None else fixed
    m0 = np.column_stack([common.response(xy, origin, profile), scene])
    guess = np.linalg.lstsq(m0 / noise[:, None], flux / noise, rcond=None)[0]
    def residual(z):
        return (flux - z[2] * common.response(xy, z[:2], profile) - scene @ z[3:]) / noise
    if fixed is not None:
        fit = least_squares(lambda v: residual(np.r_[fixed, v]), guess, x_scale='jac',
                            loss='soft_l1', f_scale=3., max_nfev=40)
        return np.r_[fixed, fit.x]
    fit = least_squares(residual, np.r_[0., 0., guess], x_scale='jac', loss='soft_l1', f_scale=3.,
                        bounds=([-.6, -.6, *([-np.inf]*4)], [.6, .6, *([np.inf]*4)]), max_nfev=40)
    return fit.x


def measure(r, star, a):
    b = common.measure(r, star)
    bright = common.measure(r, a)
    b.update({'a_' + k: v for k, v in bright.items() if k not in ('key', 'id', 'obs_id', 'release', 'det')})
    inj = []
    if 'flux' not in b:
        return b, inj
    xy, kernel, data, noise, jac, shifts = stamp(r, star)
    v = refit(xy, kernel, data, noise)
    assert abs(v[2] - b['flux']) < 1.e-4 and np.max(abs(v[:2] - [b['dx'], b['dy']])) < 1.e-5
    b['err_mJy'] = b['flux'] / b['snr']
    if bright['accepted']:
        origin = np.array([bright['dx'], bright['dy']])
        offset = (v[:2] - origin) @ jac
        b.update(dE=offset[0], dN=offset[1], fixed_mJy=refit(xy, kernel, data, noise, origin)[2])
    else:
        origin = v[:2]
    loose = (b['snr']>10 and b['core']>.90 and max(abs(b['dx']),abs(b['dy']))<.45 and b['scatter']<4.)
    if not (b['accepted'] or loose):
        return b, inj
    for temp in [600, 800, 1000, 1200]:
        add = thermal(b['wave'], temp)
        for ref, delta in zip(['moving', 'old', 'neighbour'], shifts):
            image = data + add * common.response(xy, origin + delta, kernel)
            new = refit(xy, kernel, image, noise)
            change = (new[:2] - v[:2]) @ jac
            expected = (delta @ jac) * add / (add + b['flux'])
            inj.append(dict(key=r.key, release=r.release, det=r.det, wave=b['wave'], mjd=b['mjd'],
                       anchored=bright['accepted'], accepted=b['accepted'], temp=temp, position=ref, added_mJy=add,
                       recovered=(new[2] - v[2]) / add, east=change[0], north=change[1],
                       linear_east=expected[0], linear_north=expected[1]))
    return b, inj


def run():
    wait = '--watch' in sys.argv
    while wait and not (ROOT / 'selection.csv').exists():
        time.sleep(120.)
    plan = pd.read_csv(ROOT / 'selection.csv', dtype={'id': str})
    star, a = target(), primary()
    while True:
        results, injected = [], []
        for r in plan.itertuples():
            path = CACHE / (r.key + '.json')
            if not path.exists():
                if not file_for(r).exists():
                    continue
                b, inj = measure(r, star, a)
                path.write_text(json.dumps([b, inj], default=lambda o: o.item()))
                print(r.key, b['accepted'], b['a_accepted'], round(b.get('flux', 0), 3), flush=True)
            b, inj = json.loads(path.read_text())
            results.append(b)
            injected.extend(inj)
        if not wait or len(results) == len(plan) or (ROOT / 'manifest.csv').exists():
            break
        time.sleep(60.)
    out = pd.DataFrame(results)
    out.to_csv(ROOT / 'photometry.csv', index=False, float_format='%.11g')
    pd.DataFrame(injected).to_csv(ROOT / 'injected.csv', index=False, float_format='%.9g')
    print(out.groupby(['release', 'det'])[['accepted', 'a_accepted']].sum())


if __name__ == '__main__':
    run()
