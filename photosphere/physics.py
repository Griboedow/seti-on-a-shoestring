"""Use optical information to predict the spectrum, then calibrate its errors on controls."""
from sample import A, B, ROOT, REPO, SCR, old, standards, save, np, pd, sys
from atmosphere import channels, images, spectrum, reference
from atlas import mad


def all_d6():
    q = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    q = q[q.accepted & q.wave.between(4.45,4.98)].copy()
    n = q.groupby('id').size()
    q = q[q.id.isin(n[n>=7].index)]
    return pd.concat([images(),q],ignore_index=True)


def interpolate(v, value, axis):
    p = v.sort_values(axis)
    if not np.isfinite(value) or value < p[axis].min() or value > p[axis].max():
        return None
    j = np.clip(np.searchsorted(p[axis].to_numpy(),value), 1,len(p)-1)
    f = (value-p[axis].iloc[j-1]) / (p[axis].iloc[j]-p[axis].iloc[j-1])
    return p.index[j-1], p.index[j], f


def ratios(grid, phot):
    w, bw = phot.wave.to_numpy(), phot.bandwidth.to_numpy()
    output = []
    for model in grid.itertuples():
        x,y = spectrum(SCR / model.model, 'g%02d'%round(model.logg*10))
        f = channels(x,y,w,bw) / model.Ks
        assert np.all(f>0.)
        output.append(f)
    return np.array(output)


def run(include_d6):
    grid = pd.read_csv(ROOT/'grid.csv')
    r = pd.read_csv(ROOT/'reference.csv',dtype={'id':str}).set_index('id')
    g = pd.read_csv(ROOT/'gaia.csv',dtype={'id':str}).set_index('id')
    obs = r.join(g.drop(columns=['sample']).rename(columns={'bp_rp':'bp_rp_4'}))
    v = pd.read_csv(REPO/'companion'/'robust.csv').iloc[0].star
    decoupled = r.loc[A,'W3mag']-2.5*np.log10(v)
    obs.loc[B,'W3mag'] = decoupled
    obs = obs.loc[standards().id]
    phot = all_d6() if include_d6 else images().reset_index(drop=True)
    d6 = ratios(grid,phot)
    results = []
    for (m,logg),sub in grid.groupby(['mh','logg']):
        for i,row in obs.iterrows():
            spec = [('BP_RP',row.bp_rp_4,'BP_RP'),
                    ('G_RP',row.phot_g_mean_mag-row.phot_rp_mean_mag,'G_RP'),
                    ('RP_Ks',row.phot_rp_mean_mag-row.Ksmag,'RP_Ks'),
                    ('XP',row.teff_gspphot,'teff'),
                    ('RVS',row.teff_gspspec_calib,'teff')]
            for label,value,axis in spec:
                weights = interpolate(sub,value,axis)
                if weights is None:
                    continue
                a,b,t = weights
                # Interpolate colours and, equivalently, log spectral ratios.
                def interp(key):
                    return (1.-t)*grid.loc[a,key]+t*grid.loc[b,key]
                teff = interp('teff')
                w3 = row.Ksmag-interp('Ks_W3')
                kpred = row.phot_rp_mean_mag-interp('RP_Ks')
                w2 = row.Ksmag-interp('Ks_W2')
                for release in (['dr1','qr3'] if i==B else ['dr1']):
                    record = dict(id=i, method=label, mh=m, logg=logg, release=release,
                               teff=teff,Ks_pred=kpred,Ks_delta=kpred-row.Ksmag,
                               W2_pred=w2,W2_delta=w2-row.W2mag,W3_pred=w3,W3_delta=w3-row.W3mag)
                    idx = phot.index[(phot.id==i)&(phot.release==release)].to_numpy()
                    if len(idx):
                        scale = reference('Ks')*10**(-.4*row.Ksmag)
                        y = scale*d6[a,idx]**(1.-t)*d6[b,idx]**t
                        fit = phot.loc[idx,'flux'].to_numpy()/y
                        record.update(n=len(idx),predicted_mJy=np.median(y),ratio=np.median(fit))
                    results.append(record)
    stars = pd.DataFrame(results)
    base = stars[stars.id==B]
    summaries = []
    for s in base.itertuples():
        group = stars[(stars.id!=B)&(stars.method==s.method)&(stars.mh==s.mh)&(stars.logg==s.logg)]
        delta = group.W3_delta.dropna()
        entry = dict(method=s.method, mh=s.mh, logg=s.logg, release=s.release, teff=s.teff,
                    predicted_mJy=s.predicted_mJy, raw_ratio=s.ratio, Ks_delta=s.Ks_delta,
                    W3_pred=s.W3_pred, W3_delta=s.W3_delta, n_W3=len(delta),
                    W3_control_median=delta.median(), W3_mad=mad(delta), W3_corrected=s.W3_delta-delta.median())
        if include_d6:
            ratios_new = group.ratio.dropna().to_numpy()
            med = np.median(ratios_new)
            loo = np.array([x/np.median(np.delete(ratios_new,j)) for j,x in enumerate(ratios_new)])
            entry.update(n_controls=len(loo), control_ratio=med, adjusted=s.ratio/med, loo_mad=mad(loo),
                         rank=1+int(np.sum(loo>=s.ratio/med)))
        summaries.append(entry)
    out = pd.DataFrame(summaries)
    if include_d6:
        save(stars[(stars.mh==0.)&(stars.logg==5.)], 'atmosphere_stars.csv')
        save(out,'atmosphere_summary.csv')
    else:
        save(out,'predictions.csv')
    print(out.query("mh==0 and logg==5 and release=='dr1'").round(5).to_string(index=False))


if __name__ == '__main__':
    run('--d6' in sys.argv)
