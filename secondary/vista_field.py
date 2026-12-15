"""Use the same VISTA detectors and field to test the putative neighbour."""
import io
import time
import requests
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from scipy.spatial import cKDTree
from vista_data import ROOT, SCR, CAT, SODA, catalogues
from vista_fit import NEIGHBOUR, TARGET, ANGLE, weights, scatter, xy_grid, direction


def background():
    path = SCR / 'vhs_background_full.csv'
    if not path.exists():
        query = ("SELECT TOP 100000 SOURCEID,RA2000,DEC2000,MERGEDCLASS,KSAPERMAG3,KSAPERMAG3ERR,"
                 "KSPPERRBITS,JAPERMAG3,JAPERMAG3ERR FROM safcat.VHS_CAT_V3 WHERE "
                 "1=CONTAINS(POINT('ICRS',RA2000,DEC2000),CIRCLE('ICRS',319.113,-28.49888,0.53))")
        res = requests.get(CAT, params=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv',
                                          QUERY=query, MAXREC=100000), timeout=(15, 120))
        res.raise_for_status()
        path.write_bytes(res.content)
    d = pd.read_csv(path)
    assert 20000 < len(d) < 100000
    return d


def bright_stars():
    def get(tag, args):
        p = SCR / (tag + '_bright.tsv')
        if not p.exists():
            u = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
            res = requests.get(u, params={'-c': '319.113 -28.49888', '-c.rs': 1240, **args},
                               timeout=(12, 60))
            res.raise_for_status()
            p.write_bytes(res.content)
        t = [z for z in p.read_text(encoding='utf-8').splitlines() if z.strip() and not z.startswith('#')]
        return pd.read_csv(io.StringIO('\n'.join(t[:1] + t[3:])), sep='\t', skipinitialspace=True)
    tm = get('tmass', {'-source': 'II/246/out', '-out.max': 1000, 'Kmag': '<12.5',
                       '-out': 'RAJ2000,DEJ2000,2MASS,Jmag,e_Jmag,Kmag,e_Kmag,Qflg,Cflg'})
    g = get('gaia', {'-source': 'I/355/gaiadr3', '-out.max': 5000, 'Gmag': '<17',
                     '-out': 'Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,BP-RP,RUWE'})
    g = g.dropna(subset=['pmRA', 'pmDE']).copy()
    def sky(dt):
        return SkyCoord(g.RA_ICRS + dt * g.pmRA / 3.6e6 / np.cos(np.radians(g.DE_ICRS)),
                        g.DE_ICRS + dt * g.pmDE / 3.6e6, unit='deg')
    j, sep, _ = sky(-16).match_to_catalog_sky(SkyCoord(tm.RAJ2000, tm.DEJ2000, unit='deg'))
    g = g.reset_index(drop=True).join(tm.iloc[j].reset_index(drop=True))
    pos = sky((56891.22 - 57388.5) / 365.25)
    g['ra14'], g['dec14'] = pos.ra.deg, pos.dec.deg
    v = background()
    jv, dv, _ = pos.match_to_catalog_sky(SkyCoord(v.RA2000, v.DEC2000, unit='deg'))
    g['vhs_J'] = v.JAPERMAG3.to_numpy()[jv]
    g['vhs_Ks'] = v.KSAPERMAG3.to_numpy()[jv]
    g['vra'] = v.RA2000.to_numpy()[jv]
    g['vdec'] = v.DEC2000.to_numpy()[jv]
    ok = ((sep.arcsec < 1.) & (dv.arcsec < 1.) & (g.Qflg == 'AAA') &
          g.Kmag.between(9.8, 11.4) & g.Jmag.between(10.3, 12.2))
    return g.loc[ok].reset_index(drop=True)


def large(r):
    p = SCR / ('wide_' + r.dp_id[-3:] + '.fits')
    if not p.exists():
        with requests.get(SODA, params={'ID': r.obs_publisher_did, 'CIRCLE': '319.113 -28.49888 0.235'},
                          timeout=(12, 180), stream=True) as resp:
            resp.raise_for_status()
            b = resp.raw.read(44_000_000)
            assert b.startswith(b'SIMPLE') and len(b) < 44_000_000
            p.write_bytes(b)
        time.sleep(2.)
    return p


def control_data(record, stars, all_angles=False):
    with fits.open(large(record)) as h:
        image, header = h[1].data, h[1].header
    w = WCS(header).celestial
    seeing = header['SEEING']
    starpos = w.all_world2pix(stars[['ra14', 'dec14']].to_numpy(), 0)
    centers = w.all_world2pix(stars[['vra', 'vdec']].to_numpy(), 0)
    fixed = w.all_world2pix([NEIGHBOUR], 0)[0]
    vec = fixed - starpos[np.where(stars.Source == TARGET)[0][0]]
    vector_sky = vec @ direction(w, starpos[np.where(stars.Source == TARGET)[0][0]])
    out = []
    for r, p, center in zip(stars.itertuples(), starpos, centers):
        if np.min(np.r_[p, np.array(image.shape)[::-1] - p]) < 45:
            continue
        x, y = xy_grid(p, 32)
        rr = np.hypot(x - center[0], y - center[1])
        a = image[y, x].astype(float)
        sky = np.median(a[(rr > 25) & (rr < 32)])
        wings = np.sum((a - sky)[(rr > 4) & (rr < 9)])
        if not np.isfinite(wings) or wings <= 0:
            continue
        # The catalogue positions locate the PSF in the VISTA frame. The
        # relative offset is the same Gaia-to-Legacy vector at every star.
        ring = []
        inverse = np.linalg.inv(direction(w, center))
        for theta in ANGLE:
            u, v = np.cos(theta), np.sin(theta)
            rotation = np.array([[u, v], [-v, u]])
            pt = center + (vector_sky @ rotation @ inverse if all_angles else vec @ rotation)
            xi, yi, wgt = weights(pt, seeing, center)
            ring.append(wgt @ image[yi, xi].astype(float))
        ring = np.asarray(ring)
        z = (ring - np.median(ring)) / scatter(ring)
        if all_angles:
            for i, val in enumerate(z):
                out.append(dict(gaia=r.Source, band=record.filter, angle=6*i, score=val))
            continue
        xi, yi, wgt = weights(p + vec, seeing, p)
        without_shift = (wgt @ image[yi, xi].astype(float) - np.median(ring)) / scatter(ring)
        entry = dict(gaia=r.Source, band=record.filter, k=r.Kmag, j=r.Jmag,
                     vhs_j=r.vhs_J, vhs_ks=r.vhs_Ks, wings=wings, rank=int((ring >= ring[0]).sum()),
                     z0=z[0], z90=z[15], z180=z[30], z270=z[45], ring_mad=scatter(ring),
                     z_uncorrected=without_shift)
        out.append(entry)
    return pd.DataFrame(out)


def field_comparison():
    field = Table.read(ROOT.parent / 'companion' / 'data' / 'field.tbl',
                       format='ascii.ipac').to_pandas()
    field = field[field.dist >= 150].copy()
    v = background()
    sc = SkyCoord(field.ra, field.dec, unit='deg')
    vc = SkyCoord(v.RA2000, v.DEC2000, unit='deg')
    t = cKDTree(vc.cartesian.xyz.value.T)
    # Count local detections to expose incomplete patches independently of
    # the particular WISE association and allow extended optical objects.
    field['n_local'] = t.query_ball_point(sc.cartesian.xyz.value.T, np.deg2rad(60/3600),
                                        return_length=True)
    plan = pd.read_csv(ROOT / 'vista_tests.csv')
    ks = plan[(plan.kind == 'tile') & (plan.band == 'KS') & plan.nominal].mag_recovery95.min()
    top = 7.321 - 2.5 * np.log10(.0578)
    faint = 7.321 - 2.5 * np.log10(.01090299)
    results = []
    for kmag in [17.5, 18., ks]:
        sel = (v.KSAPERMAG3 < kmag) & (v.KSAPERMAG3ERR < .25)
        j, dist, _ = sc.match_to_catalog_sky(vc[sel.to_numpy()])
        for bright in [top, 11.47, faint]:
            keep = (field.w3mpro <= bright) & (field.w3snr >= 5) & (field.cc_flags.str[2] == '0')
            for red in [False, True]:
                subset = keep & ((field.w2mpro - field.w3mpro > 1.5) if red else True)
                for radius in [2., 4.]:
                    results.append(dict(W3_limit=bright, ks_limit=kmag, red_only=red, radius=radius,
                                        selected=int(subset.sum()), nearby=int((subset & (dist.arcsec <= radius)).sum()),
                                        near_zero_coverage=int((subset & (field.n_local < 5)).sum())))
    pd.DataFrame(results).to_csv(ROOT / 'field_matches.csv', index=False, float_format='%.8g')


def run():
    stars = bright_stars()
    _, frames = catalogues()
    c = pd.concat([control_data(r, stars) for r in frames[frames.dataproduct_subtype.isna()].itertuples()])
    c.to_csv(ROOT / 'vista_bright.csv', index=False, float_format='%.8g')
    print(c.pivot(index='gaia', columns='band', values='z0').round(2))
    field_comparison()


if __name__ == '__main__':
    run()
