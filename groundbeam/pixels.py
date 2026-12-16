"""Reproduce the two-cadence localization diagnostic after distribution.py."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
from pathlib import Path
import sys
import time

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from space import _client, _save

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
CACHE = SCR / 'pixels'
BLOCK = 2880


def selection():
    a = pd.read_csv(ROOT/'dr24.csv').query("status=='covered'")[['node', 'separation']]
    t = pd.read_csv(ROOT/'tess.csv')
    cols = ['node', 'file', 'sha256', 'tpf_url', 'time1', 'time2', 'cad1', 'cad2', 'sap1', 'sap2']
    p = a.merge(pd.read_csv(ROOT/'predictions.csv'), on='node').merge(t[cols], on='node')
    assert len(p) == 40 and p.peak_time.nunique() == 37 and p.TIC.nunique() == 35
    return p


def read_range(url, lo, count, tag=None):
    headers = {'Range': f'bytes={lo}-{lo+count-1}', 'Accept-Encoding': 'identity'}
    if tag:
        headers['If-Match'] = tag
    with _client().get(url, headers=headers, stream=True, timeout=(15, 75)) as rep:
        rep.raise_for_status()
        bounds, total = rep.headers['Content-Range'].split('/')
        assert rep.status_code == 206 and bounds == f'bytes {lo}-{lo+count-1}'
        buf = rep.content
        assert len(buf) == count
        return buf, int(total), rep.headers['ETag']


def subset(pair):
    url, group = pair
    r = next(group.itertuples())
    dest = CACHE/url.split('/')[-1]
    if not dest.exists():
        # Map time to row using the light curve already checked by the forecast.
        lc = SCR/'space'/r.file
        assert hashlib.sha256(lc.read_bytes()).hexdigest() == r.sha256
        with fits.open(lc, memmap=False) as h:
            stamp = h[1].data['TIME']
            sel = np.flatnonzero((stamp>=group.btjd.min()-.25) & (stamp<=group.btjd.max()+.25))
            first, count = int(sel[0]), int(sel[-1]-sel[0]+1)
            n = len(stamp)
        raw, size, tag = read_range(url, 0, BLOCK*20)
        fp = io.BytesIO(raw)
        primary = fits.Header.fromfile(fp)
        tab = fits.Header.fromfile(fp)
        assert primary['TICID'] == r.TIC and primary['SECTOR'] == r.sector
        assert tab['NAXIS2'] == n and tab['PCOUNT'] == 0
        width = tab['NAXIS1']
        start = fp.tell()
        end = start+((width*n+BLOCK-1)//BLOCK)*BLOCK
        assert 0 < size-end < 200000 and width*count < 50000000
        rows = read_range(url, start+first*width, count*width, tag)[0]
        tail = read_range(url, end, size-end, tag)[0]
        # Retain exact table bytes and original WCS, updating the subset length.
        tab['NAXIS2'] = count
        tab.remove('CHECKSUM', ignore_missing=True)
        tab.remove('DATASUM', ignore_missing=True)
        tab['ROWSTART'] = first
        payload = (primary.tostring()+tab.tostring()).encode('ascii') + rows
        _save(dest, payload+b'\0'*(-len(rows)%BLOCK)+tail)
        time.sleep(.2)
    with fits.open(dest, memmap=False) as h:
        assert h[0].header['TICID'] == r.TIC and h[0].header['SECTOR'] == r.sector
        assert h[2].header['EXTNAME'] == 'APERTURE'
        return dict(TIC=r.TIC, sector=r.sector, url=url, first_row=h[1].header['ROWSTART'],
                    n=len(h[1].data), subset_sha256=hashlib.sha256(dest.read_bytes()).hexdigest())


def download(p):
    CACHE.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        files = list(pool.map(subset, p.groupby('tpf_url')))
    out = ROOT/'pixels_files.csv'
    files = pd.DataFrame(files)
    if out.exists():
        pd.testing.assert_frame_equal(pd.read_csv(out), files)
    files.to_csv(out, index=False, lineterminator='\n')
    print(len(files), 'target pixel files')


def palomar(r, checksums):
    """Only read the saved image catalogue. No archive calls in this step."""
    path = SCR/'ztf'/f'frame{r.node}.fits'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == checksums[path.name]
    with fits.open(path, memmap=False) as h:
        p, a = h[0].header, h[1].data
        assert (p['EXPID'], p['FIELDID'], p['CCDID'], p['QID'], p['FILTERID']) == (
            r.expid, r.field, r.ccdid, r.qid, {'zg': 1, 'zr': 2}[r.filtercode])
        dra = ((a['ra']-r.RA+180)%360-180)*np.cos(np.radians(r.Dec))
        sep = np.hypot(dra, a['dec']-r.Dec)*3600
        k = np.flatnonzero(sep < 180)
        k = k[np.argsort(abs(sep[k]-r.separation))]
        assert abs(sep[k[0]]-r.separation) < 1e-5 and sep[k[0]] <= 1.5
        return (np.column_stack([a['ra'][k], a['dec'][k]]), a['flags'][k].astype(int),
                a['mag'][k].astype(float)+p['MAGZP'])


def scatter(x):
    return 1.4826*np.median(abs(x-np.median(x, axis=0)), axis=0)


def reference(design, flux, valid):
    # Pixel-specific clipped fits retain the predicted scene at each pointing.
    x, y = design[valid], flux[valid]
    coef = np.linalg.lstsq(x, y, rcond=None)[0]
    for _ in range(3):
        diff = y-x@coef
        keep = abs(diff-np.median(diff, axis=0)) < 4*np.maximum(scatter(diff), 1e-5)
        normal = np.einsum('ip,ij,ik->pjk', keep, x, x)
        rhs = (diff*keep).T@x
        coef += (np.linalg.pinv(normal)@rhs[..., None])[:, :, 0].T
    return design@coef


class Search:
    """Profile the tilted background and flux at all pixel centres, then refine."""
    def __init__(self, xy, error):
        self.xy = xy
        self.error = error
        background = np.column_stack([np.ones(len(xy)), xy])/error[:, None]
        self.basis = np.linalg.qr(background)[0]
        trial = self.kernel(xy[:, None, :])/error
        trial -= (trial@self.basis)@self.basis.T
        self.bank = trial/np.linalg.norm(trial, axis=1)[:, None]

    def kernel(self, p):
        return np.exp(-np.sum((self.xy-p)**2, axis=-1)/(2*.9**2))/(2*np.pi*.9**2)

    def remove(self, data):
        v = data/self.error
        return v-self.basis@(self.basis.T@v)

    def fit(self, image, noise=None):
        a = self.remove(image)
        seed = self.xy[np.argmax(self.bank@a)]
        def solve(p):
            g = self.remove(self.kernel(p))
            n = np.linalg.norm(g)
            score = max(0., a@g/n)
            return a-g*(score/n), score/n, score, g/n
        p = least_squares(lambda pos: solve(pos)[0], seed, max_nfev=32,
                          bounds=(-.5, self.xy.max(axis=0)+.5)).x
        _, flux, score, filt = solve(p)
        if noise is not None:
            score /= max(1., scatter((noise/self.error)@filt))
        return p, flux, score


def pairs(valid, cad):
    used = []
    for j in np.flatnonzero(valid):
        if used and j <= used[-1]+1:
            continue
        if j+1 < len(cad) and valid[j+1] and cad[j+1] == cad[j]+1:
            used.append(j)
    return np.array(used)


def analyze(r, checksums):
    cat, flags, mags = palomar(r, checksums)
    with fits.open(CACHE/r.tpf_url.split('/')[-1], memmap=False) as h:
        w = WCS(h[2].header)
        d = h[1].data
        assert h[1].header['BACKAPP'] and h[1].header['BJDREFI'] == 2457000
        assert abs(h[1].header['CROWDSAP']-r.crowd) < 1e-6
        assert (h[0].header['CAMERA'], h[0].header['CCD']) == (r.Camera, r.CCD)
        exposure = 86400*h[1].header['TIMEDEL']*h[1].header['DEADC']
        cad, hours = d['CADENCENO'].astype('i8'), (d['TIME']-r.btjd)*24
        event = np.flatnonzero(np.isin(cad, [r.cad1, r.cad2]))
        assert len(event) == 2 and np.diff(cad[event]).item() == 1
        dt = max(abs(d['TIME'][event]-[r.time1, r.time2]))*86400
        shift = np.column_stack([d['POS_CORR1'], d['POS_CORR2']]).astype(float)
        pixels = (h[2].data & 1) != 0
        xy = np.column_stack(np.where(pixels))[:, ::-1].astype(float)
        ap = (h[2].data[pixels] & 2) != 0
        flux = d['FLUX'][:, pixels].astype(float)
        err = d['FLUX_ERR'][:, pixels].astype(float)
        sap = flux[event][:, ap].sum(1)
        sap_rel = max(abs(sap/np.array([r.sap1, r.sap2])-1))
        assert dt < .1 and sap_rel < 1e-4
        good = ((d['QUALITY']==0) & np.isfinite(hours+shift.sum(1))
                & np.all(np.isfinite(flux+err) & (err>0), axis=1))
        quiet = good & (abs(hours)>=1.) & (abs(hours)<=6.)
        pre, post = quiet & (hours<0), quiet & (hours>0)
        if not good[event].all() or min(sum(pre), sum(post)) < 60:
            return dict(status='quality')
        design = np.column_stack([np.ones(len(cad)), hours/6, shift])
        base = reference(design, flux, quiet)
        diff = flux-base
        jj = pairs(quiet, cad)
        noise = (diff[jj]+diff[jj+1])/2
        single_err = np.maximum(err[event], scatter(diff[quiet]))
        mean_err = np.maximum(np.linalg.norm(err[event], axis=0)/2, scatter(noise))
        search = Search(xy, mean_err)
        pos, amp, snr = search.fit(diff[event].mean(0), noise)
        one = [Search(xy, e).fit(diff[j], diff[quiet]) for j, e in zip(event, single_err)]
        motion = shift[event].mean(0)
        sky = np.column_stack(w.world_to_pixel_values(cat[:, 0], cat[:, 1]))
        star = sky[0]
        norm = np.linalg.norm
        place = pos-motion
        individual = np.array([a[0] for a in one])-shift[event]
        sep = norm(sky-place, axis=1)
        offset = sep[0]
        nearest = np.argmin(sep[1:])+1 if len(sky)>1 else None
        centre = np.average(xy[ap], axis=0, weights=base[event][:, ap].mean(0))-motion
        pair_delta = norm(individual[0]-individual[1])
        fit_ra, fit_dec = w.pixel_to_world_values(*place)
        arcsec = SkyCoord(*cat[0], unit='deg').separation(SkyCoord(fit_ra, fit_dec, unit='deg')).arcsec
        options = []
        for use in (pre, post):
            residual = (flux[event]-reference(design, flux, use)[event]).mean(0)
            options.append(norm(search.fit(residual)[0]-motion-star))

        # Add source shot noise on top of the residuals of the real quiet pairs.
        def inject(point, seed):
            rng = np.random.default_rng(seed)
            for j, background in zip(jj, noise):
                centers = point+shift[j:j+2]
                source = np.stack([a[1]*search.kernel(c) for a, c in zip(one, centers)])
                added = rng.poisson(source*exposure).mean(0)/exposure
                found = search.fit(background+added)[0]
                yield found-shift[j:j+2].mean(0)
        fitted = np.array(list(inject(star, 20261216+int(r.node))))
        tests = norm(fitted-star, axis=1)
        nearby = {}
        if nearest:
            alt = sky[nearest]
            nearby.update(neighbour_ra=cat[nearest, 0], neighbour_dec=cat[nearest, 1],
                          neighbour_sep=norm(alt-star), neighbour_first=norm(individual[0]-alt),
                          neighbour_second=norm(individual[1]-alt))
            if sep[nearest] <= .5:
                # Extra contamination check for the ambiguous search areas.
                other = np.array(list(inject(alt, 30261216+int(r.node))))
                nearby.update(target_as_neighbour=sum(norm(fitted-alt, axis=1)<tests),
                              neighbour_as_target=sum(norm(other-star, axis=1)<norm(other-alt, axis=1)))
        return dict(status='ok' if snr>=5 else 'weak', dt_sec=dt, sap_rel=sap_rel,
                    crowd=r.crowd, n_before=sum(pre), n_after=sum(post), snr=snr,
                    snr1=one[0][2], snr2=one[1][2], rate_eps=amp,
                    ztf_ra=cat[0, 0], ztf_dec=cat[0, 1], ztf_flag=flags[0], ztf_mag=mags[0],
                    fit_ra=float(fit_ra), fit_dec=float(fit_dec), arcsec=arcsec, pixels=offset,
                    quiet_pixels=norm(place-centre), side_before=options[0], side_after=options[1],
                    first=norm(individual[0]-star), second=norm(individual[1]-star), split=pair_delta,
                    neighbour_pixels=sep[nearest] if nearest else np.nan,
                    neighbour_flag=flags[nearest] if nearest else -1,
                    neighbour_mag=mags[nearest] if nearest else np.nan,
                    closer=bool(nearest and sep[nearest]<offset), broad=offset>1, inconsistent=pair_delta>1,
                    agrees=snr>=5 and offset<=.5, injections=len(tests), in_half=sum(tests<=.5),
                    injection_p95=np.percentile(tests, 95), injected_within_half=np.mean(tests<=.5),
                    alternatives=sum(sep[1:]<=.5), **nearby)


def run():
    p = selection()
    download(p)
    if '--download' in sys.argv:
        return
    checksums = pd.read_csv(ROOT/'dr24_files.csv').set_index('file').sha256.to_dict()
    output = []
    for r in p.itertuples():
        row = dict(node=r.node, TIC=r.TIC, sector=r.sector, peak_time=r.peak_time,
                   cad1=int(r.cad1), cad2=int(r.cad2))
        row.update(analyze(r, checksums))
        output.append(row)
        print(r.node, row['status'], round(row.get('pixels', np.nan), 3), flush=True)
    out = pd.DataFrame(output)
    out.to_csv(ROOT/'pixels.csv', index=False, lineterminator='\n', float_format='%.10g')
    print(out[['agrees','closer','broad','inconsistent']].sum())


if __name__ == '__main__':
    run()
