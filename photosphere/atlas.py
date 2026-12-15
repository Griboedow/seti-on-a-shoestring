"""Re-measure both scans in uncompressed 2MASS Atlas JHKs images."""
from sample import A, B, SCR, REPO, gcns, old, standards, save, np, pd
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.io import fits
import io

F = ['rd_flg', 'bl_flg', 'cc_flg', 'ndet']
TAB = dict.fromkeys(F, str)
RADII = [2, 3, 4, 5, 7]
TM = '21162704-2829552'
TM_A = '21162790-2830382'


def mad(x):
    a = np.asarray(x)
    return 1.4826 * np.median(abs(a - np.median(a)))


def metadata():
    rows = []
    for src in ['fp_psc', 'pt_src_rej']:
        q = pd.read_csv(SCR / (src + '.csv'), dtype=TAB)
        assert len(q) == 1
        r = q.iloc[0]
        for i, b in enumerate('jhk'):
            rows.append(dict(table=src, scan=r.scan, jd=r.jdate, ra=r.ra, dec=r.dec, band=b,
                        quality=r.ph_qual[i], read_mode=r.rd_flg[i], blend=r.bl_flg[i],
                        contamination=r.cc_flg[i], detections=r.ndet[i*2:i*2+2], edge=r.dist_edge_ew,
                        mag=r[b+'_m'], err=r[b+'_msigcom'], chi2=r[b+'_psfchi'],
                        aperture=r[b+'_m_stdap'], aperture_rms=r[b+'_msig_stdap']))
    out = pd.DataFrame(rows)
    save(out, 'scans.csv')
    d = gcns('stars', ['GaiaEDR3', '2MASS']).set_index('id')
    ids = [A, *standards().id, *old()]
    q = pd.read_csv(SCR / 'standards.csv', dtype=TAB).set_index('designation')
    obs = q.loc[d.loc[ids, '2MASS'].str.strip()].reset_index()
    obs.insert(0, 'id', ids)
    obs.insert(1, 'sample', ['primary', 'secondary'] + ['new'] * 20 + ['earlier'] * 20)
    save(obs, 'read_modes.csv')
    print(obs.groupby(['sample', obs.rd_flg.str[-1]]).size().to_string())
    return obs


def patch(image, x, y, outer=15, inner=10, recenter=True):
    """Fit a clipped sloping sky and integrate with fractional circular pixels."""
    i, j = round(x), round(y)
    yy, xx = np.mgrid[max(j-outer,0):min(j+outer+1,image.shape[0]),
                      max(i-outer,0):min(i+outer+1,image.shape[1])]
    px, py = xx-x, yy-y
    dist = np.hypot(px, py)
    d = image[yy, xx]
    use = np.isfinite(d)
    if not use[dist < 8.5].all():
        return None
    rows = np.stack([np.ones_like(px), px, py], axis=-1)
    ring = use & (dist >= inner) & (dist <= outer)
    if ring.sum() < .60*np.pi*(outer**2 - inner**2):
        return None
    ok = ring.copy()
    for _ in range(5):
        fit = np.linalg.lstsq(rows[ok], d[ok], rcond=None)[0]
        v = d - rows @ fit
        sig = mad(v[ok])
        ok = ring & (abs(v) <= 3.5*sig)
    z = np.where(use, v, 0.)
    dx, dy = 0., 0.
    if recenter:
        for _ in range(5):
            wt = np.clip(4.5 - np.hypot(px-dx, py-dy), 0., 1.) * z
            dx, dy = (wt*px).sum()/wt.sum(), (wt*py).sum()/wt.sum()
        if np.hypot(dx, dy) > 1.:
            return None
    rr = np.hypot(px-dx, py-dy)
    ix = rr < 8
    sub = (np.arange(12) + .5)/12 - .5
    r2 = ((px[ix,None,None]-dx+sub[None,:,None])**2 +
          (py[ix,None,None]-dy+sub[None,None,:])**2)
    result = dict(x=x, y=y, dx=dx, dy=dy, sky=fit[0], sky_mad=sig, sky_n=ok.sum(), peak=z[rr<2].max())
    for r in RADII:
        result['sum'+str(r)] = (r2 < r*r).mean(axis=(1, 2)) @ z[ix]
    return result


def atlas():
    d = pd.read_csv(SCR / 'local.csv', dtype=TAB)
    coords = d[['ra', 'dec']].to_numpy()
    target = np.where(d.designation == TM)[0].item()
    primary = np.where(d.designation == TM_A)[0].item()
    outputs, stats, blanks = [], [], []
    for path in sorted(SCR.glob('*fits.gz')):
        image, h = fits.getdata(path, header=True)
        image = image.astype(float)
        xy = WCS(h).all_world2pix(coords, 0)
        band = path.name[0]
        i = 'jhk'.index(band)
        inside = np.all((xy >= 16) & (xy < np.array(image.shape[::-1])-16), axis=1)
        ok = (inside & (d.rd_flg.str[i] == '2') & (d.cc_flg.str[i] == '0') & (d.bl_flg.str[i] == '1')
              & (d.ph_qual.str[i] == 'A') & (d.prox > 12.) & (d[band + '_msigcom'] <= .06))
        good = []
        for k in np.flatnonzero(ok):
            r = patch(image, *xy[k])
            if r is None:
                continue
            alt = patch(image, *xy[k], outer=20, inner=14)
            if alt:
                r['sum_alt'] = alt['sum4']
            r.update(scan=h['SCANNO'], band=band, designation=d.designation[k], is_target=k==target,
                     mag=d.loc[k, band + '_m'], mag_err=d.loc[k, band + '_msigcom'])
            good.append(r)
        table = pd.DataFrame(good)
        assert table.is_target.sum()==1 and len(table) >= 5
        t = table[table.is_target].iloc[0]
        for r in [*map(str, RADII), '_alt']:
            col = 'sum' + r
            offset = table.mag + 2.5 * np.log10(table[col])
            keep = ~table.is_target & np.isfinite(offset)
            zp = np.median(offset[keep])
            recovered = zp - 2.5 * np.log10(t[col])
            table['mag' + r] = zp - 2.5 * np.log10(table[col])
            stats.append(dict(scan=h['SCANNO'], band=band, aperture=r, n=keep.sum(),
                              zp=zp, zp_mad=mad(offset[keep]), mag=recovered, minus_psc=recovered-t.mag,
                              fraction_above=np.mean(offset[keep] > offset[table.is_target].iloc[0])))
        outputs.append(table)
        # Negative control at positions equally far from A. The angles overlap.
        center = xy[primary]
        rad = np.linalg.norm(center-xy[target])
        for ang in np.arange(0,360,5):
            v = np.radians(ang)
            p = center + rad * np.array([np.cos(v), np.sin(v)])
            if np.linalg.norm(xy-p, axis=1).min() < 12. or not np.all(
                    (p>=16) & (p<np.array(image.shape[::-1])-16)):
                continue
            r = patch(image, *p, recenter=False)
            if r:
                blanks.append(dict(scan=h['SCANNO'], band=band, angle=ang, sky=r['sky'],
                                   ratio=r['sum4']/t.sum4))
    out = pd.DataFrame(stats)
    save(out, 'apertures.csv')
    save(pd.concat(outputs, ignore_index=True), 'profiles.csv')
    sky = pd.DataFrame(blanks)
    save(sky, 'sky.csv')
    print(out.query("aperture=='4' or band=='k'")[['scan','band','aperture','n','zp_mad','mag',
          'minus_psc']].round(5).to_string(index=False))
    print(sky.groupby(['band','scan']).ratio.agg(['count','min','median','max']).round(5).to_string())


def denis():
    text = (SCR / 'denis_field.tsv').read_text(encoding='utf-8')
    lines = [line for line in text.splitlines() if line.strip() and not line.startswith('#')]
    f = pd.read_csv(io.StringIO('\n'.join([lines[0], *lines[3:]])), sep='\t', skipinitialspace=True)
    d = pd.read_csv(SCR / 'local.csv', dtype=TAB)
    c = SkyCoord(d.ra, d.dec, unit='deg')
    q = SkyCoord(f.RAJ2000, f.DEJ2000, unit='deg')
    idx, dist, _ = q.match_to_catalog_sky(c)
    pairs = f.assign(sep=dist.arcsec).join(d.iloc[idx].reset_index(drop=True))
    t = pairs[pairs.designation == TM].sort_values('sep').iloc[0]
    results = []
    for b in ['j','k']:
        cap = b.upper()
        ok = ((pairs.Strip==t.Strip) & (pairs.sep<1.5) & (pairs.prox>8) &
              (pairs[cap+'psf']>=80) & pairs['e_'+cap+'mag'].between(.001,.15) &
              (pairs.cc_flg == '000') & (pairs.ph_qual == 'AAA') &
              (pairs.rd_flg.str['jhk'.index(b)]=='2') & (abs(pairs[b+'_m']-t[b+'_m'])<2.))
        v = pairs[ok].sort_values('sep').drop_duplicates('designation').copy()
        assert (v.designation==TM).sum() == 1
        v['diff'] = v[cap+'mag'] - v[b+'_m']
        ref = v[v.designation!=TM]
        print('DENIS', b, 'n',len(ref),'residual',v.loc[v.designation==TM,'diff'].item()-ref['diff'].median(),
              'MAD', mad(ref['diff']))
        keep = v[['DENIS','designation','Strip','sep',cap+'mag','e_'+cap+'mag',b+'_m',b+'_msigcom','diff']]
        keep.columns = ['name','tmass','strip','separation','denis_mag','denis_err','psc_mag','psc_err','diff']
        results.append(keep.assign(band=b))
    save(pd.concat(results), 'denis.csv')


if __name__ == '__main__':
    metadata()
    atlas()
    denis()
