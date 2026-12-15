"""Use the published W3 cost surface only after locating the red optical residual."""
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from vista_data import ROOT, SCR
from vista_fit import inputs, reference, weights, scatter, ANGLE, inject_response
from locate import sources


def centers():
    m = pd.read_csv(ROOT / 'residual_maps.csv')
    kd = pd.read_csv(SCR / 'ps1wide.csv')
    ps1_epoch = 2016. + (kd.epochMean.median() - 57388.5) / 365.25
    places = [('Legacy', np.zeros(2), 2016.)]
    for label, epoch in [('PS1_red', ps1_epoch), ('VISTA', 2016. + (56891.22 - 57388.5) / 365.25)]:
        p = m.loc[m[label].idxmax()]
        places.append((label, np.array([p.east, p.north]), epoch))
    return places


def test_cost(places):
    a = np.load(ROOT.parent / 'companion' / 'profile.npz')
    f = RegularGridInterpolator((a['yy'][:, 0], a['xx'][0, :]), a['loss'])
    pm = np.array([.056637, -.034466])
    out = []
    for label, offset, epoch in places:
        for variant in ['fixed', 'comoving']:
            v = a['known'] + offset - (pm * (epoch - 2010.5) if variant == 'comoving' else 0.)
            out.append(dict(reference=label, motion=variant, epoch=epoch, east=offset[0], north=offset[1],
                            east_2010=v[0], north_2010=v[1], sep_arcsec=np.linalg.norm(v),
                            cost=float(f(v[::-1])[0]), cost_at_star=float(f([0., 0.])[0])))
    pd.DataFrame(out).to_csv(ROOT / 'old_cost.csv', index=False, float_format='%.8g')
    print(pd.DataFrame(out).round(3).to_string(index=False))


def cross_band(places):
    cat, frames, gaia = inputs()
    from astropy.io import fits
    from astropy.wcs import WCS
    from vista_data import cutout
    rows = []
    for band, im, center, coord, jac, fw, radius in sources():
        if band not in ['Y', 'J', 'Ks']:
            continue
        rec = next(frames[(frames['filter'] == band) & frames.dataproduct_subtype.isna()].itertuples())
        w = WCS(fits.getheader(cutout(rec), 1)).celestial
        ref, stamps, _, _ = reference(cat, band.upper(), im, w, fw, gaia)
        from vista_fit import NEIGHBOUR
        inv = np.linalg.inv(jac)
        for method in ['radial', 'cubic']:
            def at(pos, c=None):
                ix, iy, wt = weights(pos, fw, c, method=method)
                return wt @ im[iy, ix]
            norm = np.median([at([r.x, r.y]) / r.signal for r in ref.itertuples()])
            for name, shift, epoch in places:
                vec = (NEIGHBOUR - coord) * [3600 * np.cos(np.radians(coord[1])), 3600.] + shift
                v, trans = [], []
                for a in ANGLE:
                    rot = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
                    pos = center + vec @ rot @ inv
                    x, y, wt = weights(pos, fw, center, method=method)
                    v.append(wt @ im[y, x] / norm)
                    trans.append(inject_response(stamps, x, y, pos, wt) / norm)
                v, trans = np.asarray(v), np.asarray(trans)
                peak = v[0] - np.median(v)
                req = np.where(trans > 0., (v.max() - v[:, None])/trans, np.inf)
                rows.append(dict(band=band, method=method, reference=name, separation=np.linalg.norm(vec),
                                 amp16=peak, ring_mad=scatter(v), rank=int((v >= v[0]).sum()),
                                 approximate_mag=16 - 2.5 * np.log10(peak) if peak > 0 else np.nan,
                                 mag_recovery95=16 - 2.5 * np.log10(np.quantile(req, .95))))
    z = pd.DataFrame(rows)
    z.to_csv(ROOT / 'cross_band.csv', index=False, float_format='%.9g')
    print(z[z.method == 'radial'].round(4).to_string(index=False))


def run():
    points = centers()
    test_cost(points)
    cross_band(points)


if __name__ == '__main__':
    run()
