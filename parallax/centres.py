"""Fit the Sector 1 pixel response to two flashes. See centres.md."""
import csv
import hashlib
import itertools
from pathlib import Path
import time

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
CACHE = SCR / 'centres'
IDS = (4705426226579360640, 4700603871659449344)
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
PRF = 'https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0001/'
HASH = {1: 'e61a893224eb902ac27acf133fad6933af86d219a33a1d6427608fde488727a8',
        4: '96c50b8ddb9cc11cdbb0848e86756b8cccd6de5270aa4804ca8f218da0c33bc4'}
Y, X = np.indices((21, 21))
SESSION = requests.Session()
SESSION.mount('https://', HTTPAdapter(max_retries=Retry(total=4, backoff_factor=1,
                                                        status_forcelist=[429, 500, 502, 503, 504])))


def rows(file, source):
    with (ROOT / file).open() as fp:
        return [r for r in csv.DictReader(fp) if int(r['source_id']) == source and r['event'] == '0']


def exposure(source, r):
    assert source in IDS and r['sector'] == '1' and r['camera'] == '3'
    p = SCR / f'images_{source}_0.npz'
    if not p.exists():
        from ffi import cutout
        data = cutout(1, 3, int(r['ccd']), float(r['tdb']), float(r['ra_now']), float(r['dec_now']))
        np.savez_compressed(p, **data)
    with np.load(p, allow_pickle=False) as archive:
        d = {k: archive[k] for k in archive.files}
    assert d['sha256'].tolist() == [v['sha256'] for v in rows('images.csv', source)]
    assert (d['quality'] == 0).all() and not d['mask'].any()
    assert np.max(abs(d['time']-d['time'][6])) < 3.5/24
    assert np.ptp(d['x0']) == np.ptp(d['y0']) == 0
    return d


def response(ccd, d):
    # Bilinear interpolation across detector positions. Sample each trial
    # image at pixel centres from the 9x oversampled SPOC response.
    xs = (1069, 1580) if ccd == 1 else (1580, 2092)
    ys = (1025, 1536)
    x, y = [d[k][6]+d[k+'0'][6]+1 for k in ('x', 'y')]
    assert xs[0] < x < xs[1] and ys[0] < y < ys[1]
    total = np.zeros((117, 117))
    digest = hashlib.sha256()
    for row, col in itertools.product(ys, xs):
        name = f'tess2018243163601-prf-3-{ccd}-row{row:04d}-col{col:04d}.fits'
        path = CACHE / name
        if not path.exists():
            time.sleep(.5)
            reply = SESSION.get(PRF + f'cam3_ccd{ccd}/{name}', timeout=60)
            reply.raise_for_status()
            path.write_bytes(reply.content)
        digest.update(path.read_bytes())
        total += fits.getdata(path)*(1-abs(x-col)/np.ptp(xs))*(1-abs(y-row)/np.ptp(ys))
    assert digest.hexdigest() == HASH[ccd]
    grid = spline_filter(total)
    return lambda p: map_coordinates(grid, [58+9*(Y-p[1]), 58+9*(X-p[0])], prefilter=False)


def field(source, r, d, w):
    path = CACHE / f'field_{source}.csv'
    if not path.exists():
        query = f"""SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,parallax,phot_g_mean_mag,
        phot_rp_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec),
        CIRCLE('ICRS', {r['ra_now']},{r['dec_now']}, 0.075)) ORDER BY source_id"""
        reply = SESSION.get(TAP, params=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=query),
                            timeout=(20, 125))
        reply.raise_for_status()
        assert reply.content.startswith(b'source_id,')
        path.write_bytes(reply.content)
    f = pd.read_csv(path).set_index('source_id')
    dt = Time(2457000+d['time'][6], scale='tdb', format='jd').jyear - f.ref_epoch
    ra = f.ra + f.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(f.dec))
    dec = f.dec + f.pmdec.fillna(0)*dt/3.6e6
    f['x'], f['y'] = w.world_to_pixel_values(ra, dec)
    star = SkyCoord(float(r['ra_now']), float(r['dec_now']), unit='deg')
    f['sep'] = SkyCoord(ra, dec, unit='deg').separation(star).arcsec
    assert f.sep.idxmin() == source and f.loc[source, 'sep'] < .01
    dist = cdist(f[['x', 'y']], f[['x', 'y']])
    mag = f.phot_rp_mean_mag.fillna(f.phot_g_mean_mag-1).fillna(23).to_numpy()
    f['crowd'] = np.where((dist<=3) & (dist>0), 10**(-.4*(mag[None, :]-mag[:, None])), 0).sum(1)
    f['radius'] = np.hypot(f.x-d['x'][6], f.y-d['y'][6])
    return f.sort_values('sep')


def fit(image, error, model, roi, start=None):
    x, y = X[roi], Y[roi]
    def solve(pos):
        design = np.stack([model(pos)[roi], np.ones(x.size), x-x.mean(), y-y.mean()], axis=1)
        design /= error[roi, None]
        vec = image[roi]/error[roi]
        coef = np.linalg.lstsq(design, vec, rcond=None)[0]
        return design@coef-vec, coef[0]
    if start is None:
        j = np.argmax(image[roi])
        start = [x[j], y[j]]
    p = least_squares(lambda pos: solve(pos)[0], start, max_nfev=40).x
    return p, solve(p)[1]


def offset(w, p, ref):
    a = SkyCoord(*w.pixel_to_world_values(*ref), unit='deg')
    b = SkyCoord(*w.pixel_to_world_values(*p), unit='deg')
    return np.array([v.arcsec for v in a.spherical_offsets_to(b)])


def measure(source):
    r, = rows('predictions.csv', source)
    d = exposure(source, r)
    w = WCS(str(d['wcs'][6]))
    f = field(source, r, d, w)
    model = response(int(r['ccd']), d)
    star, near = f[['x', 'y']].to_numpy()[:2]
    shift = offset(w, near, star)
    flux = d['flux'].astype(float)
    flux -= np.median(flux[:, np.hypot(X-10, Y-10)>5], axis=1)[:, None, None]
    side = np.arange(13) != 6
    radius = np.hypot(X-10, Y-10)
    def difference(j, use, pos=None, amp=0., size=4.2):
        base = np.median(flux[use], axis=0)
        noise = 1.4826*np.median(abs(flux[use]-base), axis=0)
        error = np.maximum(d['err'][j], noise)*np.sqrt(1+np.pi/(2*use.sum()))
        image = flux[j]-base
        if pos is not None:
            image += amp*model(pos)
        return fit(image, error, model, radius < size)
    pos, amp = difference(6, side)
    sky = offset(w, pos, star)
    norm = np.linalg.norm
    options = [(np.arange(13)<6, 4.2), (np.arange(13)>6, 4.2), (side, 2.8), (side, 6.5)]
    variants = [norm(offset(w, difference(6, use, size=size)[0], star)) for use, size in options]

    # Empirical astrometric offsets of relatively isolated field stars.
    refs = f[(f.phot_rp_mean_mag<16) & (f.crowd<.35) & f.x.between(2, 18)
             & f.y.between(2, 18) & (f.sep>80)]
    reference = []
    for center in refs[['x', 'y']].to_numpy():
        patch = np.hypot(X-center[0], Y-center[1]) < 2.25
        point, _ = fit(np.median(flux[side], axis=0), d['err'][6], model, patch, center)
        reference.append(offset(w, point, center))
    bias = np.median(reference, axis=0)

    # Each control retains real residuals, including possible tails of a flare.
    def control(size):
        inject = [[], []]
        for j in np.flatnonzero(side):
            use = side & (np.arange(13) != j)
            for k, center in enumerate((star, near)):
                trial, _ = difference(j, use, center, amp, size=size)
                inject[k].append(offset(w, trial, star))
        return tuple(map(np.array, inject))
    a, b = control(4.2)
    ca, cb = control(2.8)
    # A distant bright star produces large residuals in four controls.
    # Keep these in the results and separately refit without failed controls.
    far = (norm(a, axis=1)>norm(shift)) & (norm(b-shift, axis=1)>norm(shift))
    subset = side.copy()
    subset[side] = ~far
    clean_pos, clean_amp = difference(6, subset)
    outer = f[(f.radius>3) & (f.radius<6)].phot_rp_mean_mag.idxmin()
    x, y = f.loc[outer, ['x', 'y']]
    core = np.hypot(X-x, Y-y) < 1.9
    def residual(j):
        base = np.median(flux[side & (np.arange(13)!=j)], axis=0)
        return np.max(abs(flux[j]-base)[core])
    wing = [residual(j) for j in np.flatnonzero(side)]
    inside = f[(f.index != source) & (f.radius <= 2.5)]
    bright = inside.phot_rp_mean_mag.idxmin()
    return dict(source_id=source, ffi=d['index'][6], date_utc=Time(2457000+d['time'][6],
                scale='tdb', format='jd').utc.isot[:10], prf_eps=amp, east=sky[0], north=sky[1],
                separation=norm(sky), before=variants[0], after=variants[1],
                small_fit=variants[2], wide_fit=variants[3], references=len(refs),
                ref_east=bias[0], ref_north=bias[1], corrected=norm(sky-bias),
                neighbour_id=f.index[1], neighbour_g=f.phot_g_mean_mag.iloc[1],
                neighbour_separation=norm(shift), source_to_neighbour=norm(sky-shift),
                neighbours_in_aperture=len(inside), brightest_rp_id=bright,
                brightest_rp=inside.loc[bright, 'phot_rp_mean_mag'], brightest_sep=inside.loc[bright, 'sep'],
                controls=len(a), injected_max=norm(a, axis=1).max(), neighbour_max=norm(b-shift, axis=1).max(),
                target_as_neighbour=sum(norm(a-shift, axis=1)<norm(a, axis=1)),
                neighbour_as_target=sum(norm(b, axis=1)<norm(b-shift, axis=1)),
                both_far=int(far.sum()), compact_target_max=norm(ca, axis=1).max(),
                compact_neighbour_max=norm(cb-shift, axis=1).max(),
                compact_confusions=sum(norm(ca-shift, axis=1)<norm(ca, axis=1))
                + sum(norm(cb, axis=1)<norm(cb-shift, axis=1)),
                outer_id=outer, outer_g=f.loc[outer, 'phot_g_mean_mag'], outer_sep=f.loc[outer, 'sep'],
                outer_central_eps=residual(6), outer_control_max_eps=max(wing),
                refit_separation=norm(offset(w, clean_pos, star)), refit_eps=clean_amp)


if __name__ == '__main__':
    CACHE.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(map(measure, IDS))
    result.to_csv(ROOT / 'centres.csv', index=False, lineterminator='\n', float_format='%.9g')
    print(result.to_string(index=False))
