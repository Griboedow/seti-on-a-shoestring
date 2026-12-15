"""Localize the early TIC 401422330 flares. Run history.py, then pixels.py.

Use the calibrated, background-subtracted MAST target pixel series. Fit a
constant plus the SPOC pixel response (PRF) to both the quiet and difference
images. Differential offsets are on the tangent plane, east and north in
arcseconds. WCS offsets compare the flare to Gaia with measured pointing.
Unprefixed offsets compare the flare to the quiescent PRF location. Control
errors describe random scatter for a fixed source shape. They exclude colour,
focus, PRF mismatch and unresolved sources. See the chromatic caveat in
https://arxiv.org/abs/2108.10670 and the TESS data product definitions at
https://archive.stsci.edu/missions-and-data/tess/data-products
"""
import itertools
import time

from astropy.wcs import WCS
from requests.adapters import HTTPAdapter
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from urllib3.util.retry import Retry

from history import CACHE, FILES, ROOT, TIC, Time, fetch, fits, hashlib, np, pd, requests

TARG = 2748791786839411072
TP = {42: 'a1b310c92fd990ad4e5a71cd50d8dce0674347d9873748d235f40ac55d721df8',
      43: '23caf0ab28079022a29651659fe2fc6313000bf4cbe39e07668be050906ea765'}
PRF = {42: '31efaf9b385ea882f34b7fcacb5838b471272466298e9cccee42b406ee34a48a',
       43: '1b748e1c87668c18bce17c8f9591294df051331bdf34f1f86b4807fca74e69eb'}
URL = 'https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
QUERY = """SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 4.81967,7.80218, 0.050)) ORDER BY source_id"""
Y, X = np.indices((11, 11))


def field():
    p = CACHE / 'field.csv'
    if not p.exists():
        r = requests.get(GAIA, params=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=QUERY),
                         timeout=100)
        r.raise_for_status()
        p.write_bytes(r.content)
    cat = pd.read_csv(p).set_index('source_id')
    assert len(cat) == 26 and TARG in cat.index
    return cat


def nearby(cat, t, wcs):
    # Gaia DR3, epoch 2016.0. Hold unknown motions fixed. Parallax of
    # the target is 0.033 arcsec and omitted from this comparison.
    dt = Time(t + 2457000, scale='tdb', format='jd').jyear - 2016.
    ra = cat.ra + cat.pmra.fillna(0) * dt / (3.6e6 * np.cos(np.radians(cat.dec)))
    dec = cat.dec + cat.pmdec.fillna(0) * dt / 3.6e6
    xy = np.column_stack(wcs.world_to_pixel_values(ra, dec))
    star = xy[cat.index.get_loc(TARG)]
    rel = (xy - star) @ wcs.pixel_scale_matrix.T * 3600.
    k = np.argsort(np.linalg.norm(rel, axis=1))[1]
    return star, xy[k] - star, cat.index[k], cat.phot_g_mean_mag.iloc[k]


def response(h, sec):
    # Bilinearly interpolate the four detector grid nodes bracketing the star.
    cam, ccd = h[0].header['CAMERA'], h[0].header['CCD']
    a = h[2].header
    x, y = [a[f'CRVAL{i}P'] + a[f'CRPIX{i}'] - 1 for i in [1, 2]]
    xs = (557, 1069) if sec == 42 else (1069, 1580)
    ys = (1025, 1536) if sec == 42 else (513, 1025)
    assert xs[0] < x < xs[1] and ys[0] < y < ys[1]
    total = np.zeros((117, 117))
    digest = hashlib.sha256()
    session = requests.Session()
    retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    session.mount('https://', HTTPAdapter(max_retries=retry))
    for row, col in itertools.product(ys, xs):
        name = f'tess2019107181901-prf-{cam}-{ccd}-row{row:04d}-col{col:04d}.fits'
        p = CACHE / name
        if not p.exists():
            time.sleep(.5)
            r = session.get(URL + f'cam{cam}_ccd{ccd}/' + name, timeout=60)
            r.raise_for_status()
            p.write_bytes(r.content)
        digest.update(p.read_bytes())
        weight = (1 - abs(y-row)/np.ptp(ys)) * (1 - abs(x-col)/np.ptp(xs))
        total += weight * fits.getdata(p)
    assert digest.hexdigest() == PRF[sec]
    grid = spline_filter(total)

    def model(pos):
        return map_coordinates(grid, [58 + 9*(Y-pos[1]), 58 + 9*(X-pos[0])], prefilter=False)
    return model


def fit(image, err, model):
    # Start on the brightest pixel anywhere in the stamp, without a target prior.
    def residual(pos):
        p = model(pos)
        design = np.stack([p.ravel(), np.ones(p.size)], axis=1) / err.ravel()[:, None]
        data = (image/err).ravel()
        return design @ np.linalg.lstsq(design, data, rcond=None)[0] - data
    start = np.unravel_index(image.argmax(), image.shape)[::-1]
    return least_squares(residual, start, max_nfev=35).x


def stamp(d, j):
    # Mean of -1 through +3 cadences. Remove a separate slope and pointing
    # response in each pixel, excluding the flare and most of its decay.
    ii = j + np.r_[-60:-5, 30:61]
    ix = j + np.arange(-1, 4)
    k = np.r_[ii, ix]
    good = (d['QUALITY'][k] == 0) & np.isfinite(d['TIME'][k] + d['POS_CORR1'][k] + d['POS_CORR2'][k])
    if not good[-5:].all() or good[:-5].mean() < .8:
        return None
    ii, k = ii[good[:-5]], k[good]
    if not np.array_equal(d['CADENCENO'][k] - d['CADENCENO'][j], k-j):
        return None
    x = np.column_stack([np.ones(len(k)), (k-j)/60., d['POS_CORR1'][k], d['POS_CORR2'][k]])
    coeff = x[-5:] @ np.linalg.pinv(x[:-5])
    quiet = (coeff @ d['FLUX'][ii].reshape(len(ii), -1)).reshape(5, 11, 11)
    delta = d['FLUX'][ix] - quiet
    var = np.mean(d['FLUX_ERR'][ix].astype(float)**2, axis=0)/5
    var += np.sum(coeff.mean(0)**2) * np.mean(d['FLUX_ERR'][ii].astype(float)**2, axis=0)
    return quiet.mean(0), delta.mean(0), np.sqrt(var), delta[1], x[-5:, 2:].mean(0)


def sector(sec, cat, events):
    file, sha = FILES[sec]
    base = f'https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sec:04d}/0000/0004/0142/2330/'
    lc = fetch(base + file, sha)
    tp = fetch(base + file.replace('_lc.', '_tp.'), TP[sec])
    with fits.open(tp, memmap=False) as h, fits.open(lc, memmap=False) as l:
        assert h[0].header['TICID'] == TIC and h[0].header['SECTOR'] == sec
        assert h[1].header['BACKAPP'] and h[1].header['TUNIT5'] == 'e-/s'
        d, wcs = h[1].data, WCS(h[2].header)
        ap = (h[2].data & 2) != 0
        valid = (d['QUALITY'] == 0) & (l[1].data['QUALITY'] == 0) & np.isfinite(d['TIME'])
        assert np.array_equal(d['CADENCENO'], l[1].data['CADENCENO'])
        sap = d['FLUX'][valid][:, ap].sum(1)
        np.testing.assert_allclose(sap, l[1].data['SAP_FLUX'][valid], rtol=0., atol=.001)
        model = response(h, sec)
        sky = wcs.pixel_scale_matrix * 3600
        peaks = [np.nanargmin(abs(d['TIME'] - t)) for t in events.peak_time]
        # Disjoint quiet windows, at least four hours from all six known peaks.
        controls = [stamp(d, j) for j in range(60, len(d)-60, 126) if min(abs(j-i) for i in peaks) > 120]
        controls = [(q, diff, err, fit(q, err, model)) for q, diff, err, _, _ in
                    (c for c in controls if c is not None)]
        for j, e in zip(peaks, events.itertuples()):
            if not e.selected:
                continue
            assert abs(d['TIME'][j] - e.peak_time) < 1e-6
            star, shift, other, g = nearby(cat, d['TIME'][j], wcs)
            q, diff, err, peak, motion = stamp(d, j)
            ref, src = fit(q, err, model), fit(diff, err, model)
            offset = sky @ (src-ref)
            near = sky @ shift
            # Inject the observed quiet image shape, then a PRF on the nearest
            # neighbour at the same total strength. No extra shot noise is added.
            amp = diff[ap].sum() / q[ap].sum()
            centered, displaced = [], []
            for quiet, noise, sigma, center in controls:
                signal = amp * (quiet - np.median(quiet))
                centered.append(sky @ (fit(noise + signal, sigma, model) - center))
                alt = amp * q[ap].sum() / model(ref)[ap].sum() * model(center + shift)
                displaced.append(sky @ (fit(noise + alt, sigma, model) - center))
            c, b = np.array(centered), np.array(displaced)
            length = lambda a: np.linalg.norm(a, axis=-1)
            raw = sky @ (src - star - motion)
            # Alternate local reference without a fitted pointing response.
            off = j + np.arange(-30, -5)
            pre = np.median(d['FLUX'][off[d['QUALITY'][off] == 0]], axis=0)
            alt_src = fit(diff + q - pre, err, model)
            yield dict(tic=TIC, sector=sec, peak_time=e.peak_time, gaia_dr3=TARG,
                       neighbour_dr3=other, neighbour_G=g, neighbour_arcsec=length(near),
                       wcs_east=raw[0], wcs_north=raw[1], wcs_arcsec=length(raw),
                       wcs_to_neighbour_arcsec=length(raw-near), quiet_wcs_arcsec=length(sky @ (ref-star-motion)),
                       east=offset[0], north=offset[1], offset_arcsec=length(offset),
                       peak_only_arcsec=length(sky @ (fit(peak, err, model)-ref)),
                       pre_only_arcsec=length(sky @ (alt_src-fit(pre, err, model))),
                       to_neighbour_arcsec=length(offset-near), controls=len(c),
                       injected_p95_arcsec=np.percentile(length(c), 95),
                       neighbour_p95_arcsec=np.percentile(length(b-near), 95),
                       target_as_neighbour=int(sum(length(c-near) < length(c))),
                       neighbour_as_target=int(sum(length(b) < length(b-near))))


if __name__ == '__main__':
    stars = field()
    events = pd.read_csv(ROOT / 'history.csv')
    out = pd.DataFrame(r for sec in TP for r in sector(sec, stars, events[events.sector == sec]))
    assert len(out) == 3
    out.to_csv(ROOT / 'pixels.csv', index=False, float_format='%.10g', lineterminator='\n')
    print(out.T.to_string())
