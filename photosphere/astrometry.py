"""Verify the DR3 to DR4 cross-match and compare sampled optical spectra."""
from sample import A, B, OPTICAL, ROOT, REPO, SCR, old, standards, save, gcns, np, pd
from astropy.coordinates import SkyCoord
from atlas import mad


def catalog():
    def read(name):
        return pd.read_csv(SCR / ('dr4_'+name+'.csv'), dtype={'source_id': str, 'flags_gspspec': str,
                           'flags_gspspec_ann':str}).rename(columns={'source_id':'id'}).set_index('id')
    names = pd.read_csv(ROOT / 'read_modes.csv', dtype={'id':str})
    base = gcns('stars', OPTICAL).set_index('id').loc[names.id]
    d = read('gaia_source').loc[names.id]
    assert (d.ref_epoch == 2017.5).all() and d.index.is_unique and np.array_equal(d.index, base.index)
    ra = (base.RA_ICRS + 1.5*base.pmRA/(3.6e6*np.cos(np.deg2rad(base.DE_ICRS)))) % 360.
    dec = base.DE_ICRS + 1.5*base.pmDE/3.6e6
    dist = SkyCoord(ra,dec,unit='deg').separation(SkyCoord(d.ra,d.dec,unit='deg')).arcsec
    assert np.max(dist)<.01
    phot = ['ra','dec','parallax','astrometry_origin','ruwe','phot_g_mean_mag','phot_rp_mean_mag',
            'phot_bp_mean_mag','bp_rp','blended','ipd_frac_multi_peak','phot_variable_flag',
            'phot_variable_score','phot_variable_best_class','rvs_spec_sig_to_noise']
    out = d[phot].copy()
    out.insert(0,'sample',names['sample'].to_numpy())
    out['sep_arcsec'] = dist
    out['rp4_minus_rp3'] = d.phot_rp_mean_mag-base.RPmag
    xp = read('ap_xp')
    for k in ['teff_gspphot','mh_gspphot','logg_gspphot','ag_gspphot','arp_gspphot',
              'ebpminrp_gspphot','radius_flame','flags_flame','ew_espels_halpha','ew_espels_halpha_uncertainty']:
        if k in xp:
            out[k] = xp[k]
    rvs = read('ap_rvs')
    for k in ['teff','logg','mh','alphafe']:
        for suffix in ['_calib','_lower_calib','_upper_calib','_ann']:
            col = k+'_gspspec'+suffix
            out[col] = rvs[col]
    for k in ['feh_gspspec','flags_gspspec','flags_gspspec_ann']:
        out[k] = rvs[k]
    v = read('vari_rotation_modulation')
    for k in ['num_segments','best_rotation_period','best_rotation_period_error',
              'best_rotation_period_fap','mean_fit_amplitude']:
        out[k] = v[k]
    var = pd.read_csv(SCR/'var2.csv',dtype={'source_id':str}).set_index('source_id')
    for k in ['iqr_mag_rp','iqr_mag_g_fov','mad_mag_rp','mad_mag_g_fov']:
        out[k] = var[k]
    out['two_mass_clean'] = ((names.cc_flg.astype(str).str.zfill(3)=='000') &
                        (names.bl_flg.astype(str)=='111') & (names.prox>=12.) & (names.ph_qual=='AAA')).to_numpy()
    save(out.reset_index(),'gaia.csv')
    print(out.groupby('sample')[['teff_gspphot','mh_gspphot','ag_gspphot','teff_gspspec_calib','rp4_minus_rp3',
                                       'mean_fit_amplitude']].median().round(5).to_string())
    print('DR4 checking',len(out),'largest separation (mas)',1000*max(dist))
    return out


def xp():
    tables = pd.read_csv(ROOT/'xp_inputs.csv')
    q = pd.concat([pd.read_csv(SCR / p, dtype={'source_id':str}) for p in tables.name]).set_index('source_id')
    group = pd.read_csv(ROOT/'read_modes.csv',dtype={'id':str}).set_index('id')['sample']
    q = q.loc[q.index!=A].copy()
    wave = np.arange(336.,1021.,2.)
    flux = np.array([np.fromstring(s.strip('()'),sep=',') for s in q.flux])
    assert flux.shape == (len(q),len(wave)) and q.index.is_unique
    starts = np.arange(600,1000,20)
    b = np.column_stack([flux[:,(wave>=l)&(wave<l+20)].mean(axis=1) for l in starts])
    norm = b / b.sum(axis=1)[:,None]
    t = np.log(norm)
    assert np.all(np.isfinite(t))
    delta = np.sqrt(np.mean((t[:,None,:]-t[None,:,:])**2,axis=-1))
    j = np.flatnonzero(q.index==B).item()
    good = group.loc[q.index].to_numpy()=='new'
    assert good.sum()>=10
    ranking = np.flatnonzero(good)[np.argsort(delta[j,good])]
    control = []
    for i,name in enumerate(q.index):
        mask = good & (np.arange(len(q))!=i)
        control.append(dict(id=name,sample=group[name],distance_B=delta[j,i],median_to_new=np.median(delta[i,mask]),
                    nearest_to_new=np.min(delta[i,mask]),closest_10=i in ranking[:10]))
    out = pd.DataFrame(control)
    save(out, 'spectral_distances.csv')
    summary = pd.DataFrame(dict(start_nm=starts,B=norm[j],new_median=np.median(norm[good], axis=0),
                    new_p16=np.quantile(norm[good],.16,axis=0),new_p84=np.quantile(norm[good],.84,axis=0),
                    earlier_median=np.median(norm[group.loc[q.index].to_numpy()=='earlier'],axis=0)))
    save(summary, 'spectral_shape.csv')
    print(out.groupby('sample')[['distance_B','median_to_new','nearest_to_new']].median().round(6).to_string())
    print('Analogue count closer to the new group than B',
          (out.loc[out['sample']=='new','median_to_new'] < out.loc[j,'median_to_new']).sum())


if __name__ == '__main__':
    catalog()
    if (ROOT / 'xp_inputs.csv').exists():
        xp()
