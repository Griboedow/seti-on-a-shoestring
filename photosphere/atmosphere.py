"""Passband-integrated stellar colours and a two-temperature rotation test."""
from sample import A, B, ROOT, REPO, SCR, np, pd, save
from astropy.io import fits
from functools import lru_cache
import xml.etree.ElementTree as ET
import glob

GAIA = dict(G='GAIA4.G', BP='GAIA4.Gbp', RP='GAIA4.Grp')
BANDS = ['G','BP','RP','J','H','Ks','W2','W3']
C_A = 2.99792458e18


@lru_cache(None)
def spectrum(path, gravity):
    a = fits.getdata(path,1)
    w = a['WAVELENGTH'].astype(float)
    f = a[gravity].astype(float) * w*w * 1.e26 / C_A
    valid = (w>=2000)&(w<=500000)&np.isfinite(f)&(f>=0)
    return w[valid]*1.e-4, f[valid]


@lru_cache(None)
def response(band):
    if band in ['W2','W3']:
        w, r, _ = np.loadtxt(SCR/f'RSR-{band}.txt').T
        zp = None
    else:
        tree = ET.parse(SCR/(GAIA.get(band,band)+'.xml'))
        assert tree.find('.//{*}PARAM[@name="DetectorType"]').attrib['value']=='1'
        w,r = np.array([[float(e.text) for e in row] for row in tree.findall('.//{*}TR')]).T
        w *= 1.e-4
        zp = float(tree.find('.//{*}PARAM[@name="ZeroPoint"]').attrib['value'])*1.e3
    assert np.all(np.diff(w)>0) and r.max()>0
    return w, r, zp


def mean_flux(w, f, band):
    u, r, _ = response(band)
    assert u.min() > w.min() and u.max() < w.max()
    region = (w>=u.min()) & (w<=u.max())
    x = w[region]
    weights = np.interp(x,u,r) / x
    return np.trapezoid(f[region]*weights, x) / np.trapezoid(weights,x)


@lru_cache(None)
def reference(band):
    if band in GAIA:
        return response(band)[2]
    return mean_flux(*spectrum(SCR/'alpha_lyr_stis_011.fits','FLUX'),band)


def channels(w,f,center,width):
    """Approximate each photon response by a Gaussian at its nominal wavelength."""
    i = (w>=4.2)&(w<=5.2)
    x = w[i]
    delta = (x[None,:]-np.asarray(center)[:,None]) / np.asarray(width)[:,None]
    weight = np.exp((-4.*np.log(2))*delta**2) / x
    return np.trapezoid(weight*f[i],x,axis=1)/np.trapezoid(weight,x,axis=1)


def images():
    q = pd.read_csv(REPO / 'secondary' / 'photometry.csv', dtype={'id':str})
    return q[q.accepted & (q.det==6) & q.wave.between(4.45,4.98)].copy()


def models():
    d6 = images()
    rows = []
    for path in sorted(SCR.glob('phoenix*.fits')):
        h = fits.getheader(path)
        for g in ['g45','g50','g55']:
            w, f = spectrum(path, g)
            row = dict(model=path.name, version=h['MAPKEY'], teff=float(h['TEFF']),
                       logg=int(g[1:])*.1, mh=float(h['METAL10']))
            for b in BANDS:
                row[b] = mean_flux(w, f, b)
                row[b+'_mag'] = -2.5 * np.log10(row[b] / reference(b))
            for a,b in [('G','RP'), ('BP','RP'), ('RP','Ks'), ('J','Ks'), ('H','Ks'),
                        ('Ks','W2'), ('Ks','W3'), ('W2','W3')]:
                row[a+'_'+b] = row[a+'_mag'] - row[b+'_mag']
            row['D6'] = np.median(channels(w,f,d6.wave,d6.bandwidth))
            rows.append(row)
    df = pd.DataFrame(rows)
    save(df, 'grid.csv')
    print(df.query("logg==5 and mh==0")[['teff','G_RP','BP_RP','RP_Ks','J_Ks','Ks_W2','Ks_W3']].round(4).to_string(index=False))
    return df


def optical_amplitudes():
    v = pd.read_csv(SCR/'dr4_vari_rotation_modulation.csv',dtype={'source_id':str}).set_index('source_id').loc[B]
    assert v.num_segments == 1
    record = dict(period=v.best_rotation_period, period_err=v.best_rotation_period_error,
                  fap=v.best_rotation_period_fap)
    for band in ['G','BP','RP']:
        c,s = [float(v['segments_'+band.lower()+'_'+tag+'_term'].strip('()')) for tag in ['cos','sin']]
        record[band+'_mag_pp'] = 2.*np.hypot(c,s)
    assert abs(record['G_mag_pp']-v.mean_fit_amplitude)<1.e-7
    save(pd.DataFrame([record]), 'modulation.csv')
    return record


def spot_test(df):
    a = optical_amplitudes()
    u = 10.**(-.4*a['G_mag_pp'])
    amp = 2.*(1.-u)/(1.+u)
    visit = pd.read_csv(REPO/'secondary'/'coeval_target.csv')
    span = np.ptp(visit.mjd.to_numpy())
    rows = []
    for (g,m), y in df.groupby(['logg','mh']):
        y = y.set_index('teff')
        for hot in [3300,3400,3500,3600]:
            if hot not in y.index:
                continue
            for cool in [2600,2800,3000,3200]:
                if cool not in y.index or cool>=hot:
                    continue
                p = y.loc[hot,BANDS+['D6']].astype(float)
                s = y.loc[cool,BANDS+['D6']].astype(float)
                for f in [.05,.20,.40]:
                    level = (1.-f)*p+f*s
                    pp_area = amp*level.G/(p.G-s.G)
                    if pp_area > 2.*min(f,1.-f):
                        continue
                    row = dict(temperature=hot, spot_temperature=cool, mh=m, logg=g,
                               mean_cover=f, cover_pp=pp_area)
                    diff = pp_area*(p-s)/level
                    for band, pp in diff.items():
                        row[band+'_pp'] = pp
                        row[band+'_mag_pp'] = 2.5*np.log10((1.+pp/2.)/(1.-pp/2.))
                    for band in ['W2','W3','D6']:
                        # The largest fractional change given a free phase of a sinusoidal area.
                        row[band+'_visit_span'] = abs(diff[band])*np.sin(np.pi*span/a['period'])
                        row[band+'_vs_Ks'] = (1.+abs(diff[band])/2.)/(1.-abs(diff.Ks)/2.)-1.
                        row[band+'_mean_vs_Ks'] = (level[band]/p[band])/(level.Ks/p.Ks)-1.
                    # Interpolate a single-temperature comparison in the same model grid.
                    # Matching in an observed colour removes part of the mean spot effect.
                    for blue,red in [('BP','RP'),('G','RP'),('RP','Ks')]:
                        ratio = level[blue]/level[red]
                        seq = y.sort_index()
                        axis = (seq[blue]/seq[red]).to_numpy()
                        if not np.all(np.diff(axis)>0) or not axis.min()<=ratio<=axis.max():
                            continue
                        key = blue+'_'+red
                        row[key] = -2.5*np.log10(ratio*reference(red)/reference(blue))
                        row['teff_'+key] = np.interp(ratio,axis,seq.index)
                        for band in ['W3','D6']:
                            normal = np.interp(ratio, axis, seq[band]/seq.Ks)
                            row[band+'_matched_'+key] = level[band]/level.Ks/normal-1.
                    rows.append(row)
    test = pd.DataFrame(rows)
    np.testing.assert_allclose(test.G_mag_pp, a['G_mag_pp'], atol=1.e-9)
    save(test, 'spots.csv')
    print(test[['RP_mag_pp','BP_mag_pp','Ks_pp','W2_pp','D6_pp','W3_pp','W3_visit_span','D6_vs_Ks',
                'D6_mean_vs_Ks','W3_mean_vs_Ks']].agg(['min','median','max']).round(5).to_string())


if __name__ == '__main__':
    spot_test(models())
