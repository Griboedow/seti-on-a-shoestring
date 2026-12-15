"""Fit the southern source in a deep W2 image using held-out stellar profiles."""
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import spsolve
from motion_data import file, SCR
from w2_motion import ROOT, load

BASE = ('https://portal.nersc.gov/cfs/cosmo/data/unwise/neo11/unwise-coadds/'
        'fulldepth/318/3188m288/unwise-3188m288-w2-')
N = 35
SCALE = 2.
HALF = 8
YY, XX = np.mgrid[-HALF:HALF+1,-HALF:HALF+1]
PIX = np.stack([XX.ravel(), YY.ravel()], axis=-1).astype(float)


def acquire():
    session = requests.Session()
    for label, suffix, size, sha in [
            ('w2', 'img-m', 18, 'd9193ec66d5779eaba151f6e1b55fa39043968f0ed2b2360f9de5f14aea0704b'),
            ('frames','frames', 3, 'e80f47eae700c56be10178207a7ba35e2bf989ba36967b076a792ddca08aa134')]:
        p = SCR / ('deep_' + label + '.fits')
        assert file(session, BASE + suffix + '.fits', p, size*1_000_000) == sha
    a, _, _, k, _ = load()
    img, h = fits.getdata(SCR / 'deep_w2.fits', header=True)
    w = WCS(h)
    f = fits.getdata(SCR / 'deep_frames.fits')
    r = f['coextent']
    x, y = w.all_world2pix(a[['ra','dec']].to_numpy(), 0)[k]
    ii = ((r[:,0] <= x) & (r[:,1] >= x) & (r[:,2] <= y) & (r[:,3] >= y)
          & (f['included'] > 0) & (f['weight'] > 0))
    # Bounding rectangles provide approximate time moments, not per-pixel weights.
    year = 2016. + (f['mjd'][ii] - 57388.5) / 365.25
    t = np.average(year, weights=f['weight'][ii])
    sigma = np.sqrt(np.average((year - t)**2, weights=f['weight'][ii]))
    print('Approximate mean epoch and standard deviation', round(t,3), round(sigma,3))
    sky = a[['ra','dec']].to_numpy()
    pm = a[['pmra','pmdec']].to_numpy() / 3.6e6
    pm[:,0] /= np.cos(np.radians(sky[:,1]))
    loc = w.all_world2pix(sky + (t - 2016.)*pm, 0)
    blur = w.all_world2pix(sky + (t - 2016. + sigma)*pm, 0) - loc
    delta = w.all_world2pix([[319.1132085,-28.50019381]],0)[0] - loc[k]
    rounded = np.rint(loc).astype(int)
    data = np.array([img[YY+y,XX+x].ravel()/v for (x,y), v in zip(rounded, a.w2)])
    assert np.isfinite(data).all()
    return data, loc - rounded, blur, delta, a, k


def response(profile, xy):
    if profile is None:
        return .12 * np.exp(-.5 * (xy*xy).sum(axis=-1)/1.07**2)
    u = xy*SCALE + N//2
    return map_coordinates(profile, [u[...,1], u[...,0]], order=3, prefilter=False)


def evaluate(profile, xy, smear):
    if smear is None:
        return response(profile, xy)
    # Two-point quadrature retains the leading effect of unresolved sky motion.
    delta = smear[:,None,:]
    return .5 * (response(profile, xy-delta) + response(profile, xy+delta))


def model_grid(data, offset, flux, bg):
    """Cubic B-spline coefficients for a shared, supersampled detector PSF."""
    m = np.linalg.norm(PIX,axis=1) < 6.7
    u = (PIX[m][None,:,:] - offset[:,None,:]).reshape(-1,2) * SCALE + N//2
    d = (data[:,m] - bg[:,m]) / flux[:,None]
    residual = d.ravel()
    start = np.floor(u).astype(int)
    fraction = u - start
    def basis(t):
        return np.stack([(1-t)**3, 4-6*t*t+3*t**3, 1+3*t+3*t**2-3*t**3, t**3], axis=1)/6.
    weight = (basis(fraction[:,1])[:,:,None] * basis(fraction[:,0])[:,None,:]).reshape(-1,16)
    row = np.arange(len(u)).repeat(16)
    dy, dx = np.mgrid[-1:3,-1:3]
    columns = ((start[:,1,None]+dy.ravel())*N + start[:,0,None]+dx.ravel())
    assert np.all((columns >= 0) & (columns < N*N))
    design = csr_matrix((weight.ravel(), (row,columns.ravel())), shape=(len(u),N*N))
    wt = np.ones(len(u))
    for _ in range(3):
        mt = design.multiply(wt[:,None]).T
        out = spsolve((mt @ design + eye(N*N)*.003).tocsc(), mt @ residual)
        err = design @ out - residual
        wt = np.minimum(1., .00042 / np.maximum(abs(err),1.e-9))
    result = out.reshape(N,N)
    # Confirm that tabulation and interpolation use the same spline convention.
    assert np.max(abs(design @ out - response(result,(u - N//2)/SCALE))) < 1.e-9
    return result


def fit(data, start, profile, radius, neighbour=None, smear=None, quadratic=False):
    used = np.linalg.norm(PIX,axis=1) <= radius
    grid = PIX[used]
    smooth = np.column_stack([np.ones(len(PIX)),PIX])
    if quadratic:
        smooth = np.column_stack([smooth, PIX**2, PIX[:,0]*PIX[:,1]])
    scene = np.broadcast_to(smooth[used], (len(start),used.sum(),smooth.shape[1]))
    xy = start.copy()
    weights = np.ones_like(data[:,used])
    amp = np.ones(len(start))
    for it in range(8):
        q = grid[None,:,:] - xy[:,None,:]
        star = evaluate(profile,q,smear)
        columns = [star]
        if neighbour is not None:
            columns.append(response(profile, q-neighbour))
        for axis in np.eye(2):
            step = axis*.002
            grad = (evaluate(profile,q-step,smear)-evaluate(profile,q+step,smear))/.004
            columns.append(grad)
        x = np.concatenate([np.stack(columns,axis=-1), scene],axis=-1)
        xt = np.swapaxes(x * weights[:,:,None], 1, 2)
        solution = np.linalg.solve(xt @ x, xt @ data[:,used,None])[:,:,0]
        amp = solution[:,0]
        delta = solution[:,len(columns)-2:len(columns)] / amp[:,None]
        xy += np.clip(delta,-.16,.16)
        e = data[:,used] - np.sum(x * solution[:,None,:],axis=2)
        weights = np.minimum(1., .0007 / np.maximum(abs(e), 1.e-8))
    bg = solution[:,len(columns):] @ smooth.T
    return xy, amp, bg, solution[:,1]/amp, np.sqrt(np.mean(e**2,axis=1))


def train(data, start):
    xy, amp, bg, _, _ = fit(data, start, None, 4.)
    for _ in range(3):
        profile = model_grid(data,xy,amp,bg)
        xy, amp, bg, _, _ = fit(data, xy, profile, 5.)
    return profile


def shift_image(data, bg, delta):
    p = PIX - delta
    return np.array([map_coordinates((stamp-sky).reshape(XX.shape), [p[:,1]+HALF, p[:,0]+HALF],
                                     order=3) for stamp, sky in zip(data, bg)])


def run():
    data, start, blur, delta, a, k = acquire()
    perm = np.random.default_rng(20261215).permutation(len(a))
    rows = []
    for fold, held in enumerate(np.array_split(perm, 5)):
        use = np.setdiff1d(perm, np.r_[held,k])
        profile = train(data[use], start[use])
        assert k not in use and not np.intersect1d(held,use).size
        for mode, radius, sm, quad in [('main',4.5,blur[held],False), ('narrow',3.6,blur[held],False),
                                ('wide',5.3,blur[held],False), ('unsmeared',4.5,None,False),
                                ('quadratic',4.5,blur[held],True)]:
            start_xy = start[held]
            sample = data[held]
            xy, amp, bg, _, rms = fit(sample,start_xy,profile,radius,smear=sm,quadratic=quad)
            injected = shift_image(sample, bg, delta)
            for mult in ([0., .01, .02, .04, .08] if mode == 'main' else [0., .02]):
                cat = sample + mult*injected
                z, _, _, _, _ = fit(cat,xy,profile,radius,smear=sm,quadratic=quad)
                _, _, _, ratio, two_rms = fit(cat,xy,profile,radius,delta,sm,quad)
                shift = ((z-xy) @ delta)/(delta @ delta)
                rows.append(pd.DataFrame(dict(name=a.index[held], is_b=held==k, fold=fold, mode=mode,
                    injected=mult, measured=ratio, east_shift_mas=(xy[:,0]-z[:,0])*2750.,
                    north_shift_mas=(z[:,1]-xy[:,1])*2750., response=shift, x0=xy[:,0], y0=xy[:,1],
                    dx=delta[0], dy=delta[1], one_rms=rms, two_rms=two_rms, peak_scale=amp)))
    d = pd.concat(rows)
    d.to_csv(ROOT / 'w2_image_tests.csv', index=False, float_format='%.8g')
    summaries = []
    for (mode, mul), g in d.groupby(['mode','injected']):
        original = d[(d['mode'] == mode) & (d.injected == 0)]
        measured = original[original.is_b].measured.item()
        target = g[g.is_b].iloc[0]
        controls = g[~g.is_b]
        summaries.append(dict(mode=mode,injected=mul, measured_B=target.measured,
            median=controls.measured.median(), p05=controls.measured.quantile(.05),
            p95=controls.measured.quantile(.95), n=len(controls),
            controls_le_B=int((controls.measured <= measured).sum()),
            centroid_response=np.nan if not mul else controls.response.median()/mul,
            B_response=np.nan if not mul else target.response/mul))
    g = pd.DataFrame(summaries)
    g.to_csv(ROOT / 'w2_image.csv', index=False, float_format='%.9g')
    print(g.round(5).to_string(index=False))


if __name__ == '__main__':
    run()
