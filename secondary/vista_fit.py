"""Fit point sources on the stellar halo in VISTA images, with empirical recovery."""
import warnings
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS, FITSFixedWarning
from astropy.io import fits
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from vista_data import ROOT, SCR, catalogues, comparison, cutout

warnings.filterwarnings('ignore', category=FITSFixedWarning)
NEIGHBOUR = np.array([319.1132085, -28.50019381])
TARGET = 6790307118467895040
RAD = 4.8
ANGLE = np.arange(60) * (2 * np.pi / 60.)


def scatter(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def xy_grid(center, size):
    x, y = np.rint(center).astype(int)
    j, i = np.mgrid[-size:size + 1, -size:size + 1]
    return x + i, y + j


def psf(dx, dy, fwhm):
    b = 2.8
    scale = fwhm ** 2 / (4. * (2 ** (1 / b) - 1))
    return (1. + (dx ** 2 + dy ** 2) / scale) ** (-b)


def center_star(image, pos, fwhm):
    x, y = xy_grid(pos, 5)
    d = image[y, x]
    d = (d - np.median(d)) / (np.max(d) - np.median(d))
    def fun(t):
        return (d - t[2] * psf(x - pos[0] - t[0], y - pos[1] - t[1], fwhm) - t[3]).ravel()
    fit = least_squares(fun, [0., 0., 1., 0.], bounds=([-1., -1., 0., -.5], [1., 1., 2., .5]),
                        loss='soft_l1', f_scale=.05)
    return pos + fit.x[:2]


def weights(pos, fwhm, centre=None, radius=RAD, method='radial'):
    x, y = xy_grid(pos, max(6, int(np.ceil(radius + 1))))
    sel = np.hypot(x - pos[0], y - pos[1]) <= radius
    x, y = x[sel], y[sel]
    u, v = (x - pos[0]) / radius, (y - pos[1]) / radius
    base = [psf(u * radius, v * radius, fwhm), np.ones(len(x)), u, v, u*u, u*v, v*v]
    if centre is not None and method == 'radial':
        r = np.hypot(x - centre[0], y - centre[1]) / np.linalg.norm(pos - centre)
        base.extend([r ** -3., r ** -5.])
    if method == 'cubic':
        base.extend([u ** 3, v ** 3, u*u*v, u*v*v])
    return x, y, np.linalg.pinv(np.column_stack(base))[0]


def direction(w, pos):
    a = w.all_pix2world([pos, pos + [1, 0], pos + [0, 1]], 0)
    return (a[1:] - a[0]) * [np.cos(np.deg2rad(a[0, 1])) * 3600., 3600.]


def reference(catalog, band, image, w, fwhm, gaia):
    m = catalog[band + 'APERMAG3']
    use = ((catalog.PSTAR > .8) & (m > 12.5) & (m < 18.) &
           (catalog[band + 'APERMAG3ERR'] < .06) & (catalog[band + 'PPERRBITS'] == 0))
    stars = catalog.loc[use].copy()
    stars['mag'] = m[use]
    stars['signal'] = 10 ** (-.4 * (stars.mag - 16.))
    coords = SkyCoord(stars.RA2000, stars.DEC2000, unit='deg')
    j, dist, _ = coords.match_to_catalog_sky(SkyCoord(gaia.ra14, gaia.dec14, unit='deg'))
    stars['ra14'] = gaia.ra14.to_numpy()[j]
    stars['dec14'] = gaia.dec14.to_numpy()[j]
    stars['g_sep'] = dist.arcsec
    stamps, rows = [], []
    for r in stars.itertuples():
        pos = w.all_world2pix([[r.RA2000, r.DEC2000]], 0)[0]
        if np.min(np.r_[pos, np.array(image.shape)[::-1] - pos]) < 22:
            continue
        x, y = xy_grid(pos, 14)
        data = image[y, x].astype(float)
        if not np.isfinite(data).all() or np.max(data) == np.median(data):
            continue
        found = center_star(image, pos, fwhm)
        delta = found - pos
        if np.max(abs(delta)) > .95:
            continue
        g = w.all_world2pix([[r.ra14, r.dec14]], 0)[0]
        x0, y0 = x.min(), y.min()
        data -= np.median(data)
        data /= r.signal
        stamps.append((spline_filter(data), found - [x0, y0]))
        rows.append(dict(source=r.SOURCEID, mag=r.mag, x=found[0], y=found[1], signal=r.signal,
                         gx=found[0] - g[0], gy=found[1] - g[1], gaia_sep=r.g_sep))
    t = pd.DataFrame(rows)
    ok = t[t.gaia_sep < .5]
    assert len(ok) >= 5
    shift = ok[['gx', 'gy']].median().to_numpy()
    scale = np.sqrt(abs(np.linalg.det(direction(w, np.array(image.shape)[::-1] / 2.))))
    rms = np.median(np.linalg.norm(ok[['gx', 'gy']].to_numpy() - shift, axis=1)) * scale
    return t, stamps, shift, rms


def inject_response(stamps, x, y, pos, weight):
    # Translate an unsaturated field source to the trial point. Include actual
    # PSF variations, calibration errors, interpolation and local sky removal.
    return np.array([weight @ map_coordinates(s, [y - pos[1] + p[1], x - pos[0] + p[0]],
                                              order=3, prefilter=False) for s, p in stamps])


def evaluate(catalog, record, gaia):
    p = cutout(record)
    with fits.open(p) as h:
        image, header = h[1].data.astype(float), h[1].header
    w = WCS(header).celestial
    fwhm = header['SEEING']
    band = record.filter.upper()
    ref, stamps, shift, ast = reference(catalog, band, image, w, fwhm, gaia)
    b = gaia.loc[gaia.Source == TARGET].iloc[0]
    star, near = w.all_world2pix([[b.ra14, b.dec14], NEIGHBOUR], 0) + shift
    jac = direction(w, star)
    arc = np.linalg.norm((near - star) @ jac)
    results, positions, refs = [], [], []
    kind = 'paw' if record.dataproduct_subtype == 'pawprint' else 'tile'
    for method in ['radial', 'cubic']:
        def at(pos, centre=None):
            x, y, wgt = weights(pos, fwhm, centre, method=method)
            return wgt @ image[y, x]
        z = np.array([at([r.x, r.y]) / r.signal for r in ref.itertuples()])
        norm = np.median(z)
        aref = ref.copy()
        aref['residual_mag'] = -2.5 * np.log10(np.where(z > 0, z / norm, np.nan))
        aref['dp_id'], aref['method'] = record.dp_id, method
        refs.append(aref)
        for radius in ([arc, 3.6, 6.] if method == 'radial' else [arc]):
            data, trans = [], []
            for j, a in enumerate(ANGLE):
                rot = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
                pos = star + (near - star) @ rot * radius / arc
                x, y, wgt = weights(pos, fwhm, star, method=method)
                amp = wgt @ image[y, x] / norm
                response = inject_response(stamps, x, y, pos, wgt) / norm
                data.append(amp)
                trans.append(response)
                positions.append(dict(dp_id=record.dp_id, band=band, kind=kind, method=method,
                                      radius=radius, angle_deg=6*j, amp=amp,
                                      transfer=np.median(response)))
            data, trans = np.asarray(data), np.asarray(trans)
            # Trial threshold is the highest signed amplitude anywhere on the
            # ring, including the test point. Require 95% of injected stamps
            # at all angles to exceed it. This is a recovery benchmark.
            required = np.where(trans > 0., (data.max() - data[:, None]) / trans, np.inf)
            fixed95 = np.maximum(0., data[0] - data[:, None]) / np.maximum(trans, 1.e-10)
            benchmark = 16. - 2.5 * np.log10(np.quantile(required, .95))
            fixed = 16. - 2.5 * np.log10(max(1.e-7, np.quantile(fixed95, .95)))
            results.append(dict(dp_id=record.dp_id, band=band, kind=kind, method=method, radius=radius,
                            nominal=bool(radius == arc), fwhm=record.s_resolution, n_cal=len(ref),
                            gaia_n=int((ref.gaia_sep < .5).sum()), ast_median_arcsec=ast,
                            calibration_mad_mag=scatter(aref.residual_mag.dropna().to_numpy()),
                            amp=data[0], ring_median=np.median(data), ring_mad=scatter(data),
                            rank=int((data >= data[0]).sum()), peak_angle=6*np.argmax(data),
                            med_transfer=np.median(trans), dark_transfer=np.quantile(trans, .05),
                            mag_recovery95=benchmark, mag_fixed95=fixed,
                            recovery_at_17=np.mean(required < 10**(-.4)),
                            recovery_at_18=np.mean(required < 10**(-.8))))
    return results, positions, pd.concat(refs, ignore_index=True)


def inputs():
    cat, frames = catalogues()
    _, g = comparison()
    g = g.dropna(subset=['pmRA', 'pmDE']).copy()
    delta = (frames.t_min.mean() - 57388.5) / 365.25
    g['ra14'] = g.RA_ICRS + delta * g.pmRA / 3.6e6 / np.cos(np.radians(g.DE_ICRS))
    g['dec14'] = g.DE_ICRS + delta * g.pmDE / 3.6e6
    return cat, frames, g


def run():
    cat, frames, g = inputs()
    rows, ring, refs = [], [], []
    for record in frames.itertuples():
        res, local, cal = evaluate(cat, record, g)
        rows.extend(res)
        ring.extend(local)
        refs.append(cal)
        print(record.dp_id, record.filter, res[0]['rank'], round(res[0]['mag_recovery95'], 2), flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(ROOT / 'vista_tests.csv', index=False, float_format='%.9g')
    pd.DataFrame(ring).to_csv(ROOT / 'vista_angles.csv', index=False, float_format='%.8g')
    pd.concat(refs, ignore_index=True).to_csv(ROOT / 'vista_calibration.csv', index=False, float_format='%.8g')
    print(table.query("kind=='tile' and nominal").round(4).to_string(index=False))


if __name__ == '__main__':
    run()
