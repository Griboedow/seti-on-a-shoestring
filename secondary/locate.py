"""Explore optical and near-infrared residuals near the secondary's halo."""
import numpy as np
import pandas as pd
from astropy.wcs import WCS
from astropy.io import fits
from vista_data import ROOT, SCR, cutout
from vista_fit import inputs, reference, direction, weights, scatter, TARGET, NEIGHBOUR
from optical import fit_star

XY = np.linspace(-1.5, 1.5, 31)


def sources():
    cat, frames, gaia = inputs()
    b = gaia[gaia.Source == TARGET].iloc[0]
    for r in frames[frames.dataproduct_subtype.isna()].itertuples():
        with fits.open(cutout(r)) as h:
            hdr, im = h[1].header, h[1].data.astype(float)
        w = WCS(hdr).celestial
        fw = hdr['SEEING']
        _, _, shift, _ = reference(cat, r.filter.upper(), im, w, fw, gaia)
        center = w.all_world2pix([[b.ra14, b.dec14]], 0)[0] + shift
        yield r.filter, im, center, np.array([b.ra14, b.dec14]), direction(w, center), fw, 4.8
    widths = pd.read_csv(ROOT / 'optical.csv').query("method=='radial'").set_index('band')
    dt = (pd.read_csv(SCR / 'ps1wide.csv').epochMean.median() - 57388.5) / 365.25
    coord = np.array([b.RA_ICRS + dt * b.pmRA / 3.6e6 / np.cos(np.radians(b.DE_ICRS)),
                      b.DE_ICRS + dt * b.pmDE / 3.6e6])
    for band in 'grizy':
        im, hdr = fits.getdata(SCR / ('ps1-' + band + '.fits'), header=True)
        w = WCS(hdr).celestial
        nominal = w.all_world2pix([coord], 0)[0]
        center = fit_star(im, nominal)[0]
        fw = widths.loc[band].fwhm_arcsec / .25
        yield band, im, center, coord, direction(w, center), fw, 8.5


def mapping(im, center, coord, jac, fw, radius):
    vector = (NEIGHBOUR - coord) * [3600 * np.cos(np.radians(coord[1])), 3600.]
    inv = np.linalg.inv(jac)
    def at(offset):
        x, y, wt = weights(center + offset @ inv, fw, center, radius=radius)
        return wt @ im[y, x].astype(float)
    ring = np.arange(60) * (2 * np.pi / 60.)
    directions = np.column_stack([np.cos(ring), np.sin(ring)])
    radii = np.arange(3., 7.6, .2)
    vals = np.array([[at(r * d) for d in directions] for r in radii])
    med = np.median(vals, axis=1)
    spread = np.array([scatter(z) for z in vals])
    score = np.empty((len(XY), len(XY)))
    for i, y in enumerate(XY):
        for j, x in enumerate(XY):
            point = vector + [x, y]
            r = np.linalg.norm(point)
            score[i, j] = ((at(point) - np.interp(r, radii, med)) /
                           np.interp(r, radii, spread))
    return score


def run():
    maps = {}
    for b, *args in sources():
        maps[b] = mapping(*args)
    out = {'east': np.tile(XY, len(XY)), 'north': np.repeat(XY, len(XY))}
    for label, bands in [('PS1_red', ['i', 'z', 'y']), ('VISTA', ['Y', 'J', 'Ks']),
                         ('all', list('grizy') + ['Y', 'J', 'Ks'])]:
        z = np.mean([np.clip(maps[b], -3, 3) for b in bands], axis=0)
        out[label] = z.ravel()
        i, j = np.unravel_index(z.argmax(), z.shape)
        print(label, round(XY[j], 2), round(XY[i], 2), round(z[i, j], 2), round(z[15, 15], 2))
    pd.DataFrame(out).to_csv(ROOT / 'residual_maps.csv', index=False, float_format='%.7g')


if __name__ == '__main__':
    run()
