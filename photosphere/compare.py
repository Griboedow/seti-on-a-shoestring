"""Primary D6 comparison with the new optical standards and the old target images."""
from sample import A, B, ROOT, REPO, SCR, old, standards, save, np, pd, sys
from atlas import mad
from atmosphere import response, reference

sys.path.insert(0,str(REPO/'colour'))
import spectrum as control
sys.path.insert(0,str(REPO/'secondary'))
from forecast import thermal


def forecast600():
    # Same Ks contamination adjustment as in the original thermal prediction.
    p = pd.read_csv(REPO/'companion'/'robust.csv').iloc[0].star
    ratio = 10.**(-.4*(9.859+.327-7.321))
    w, r, _ = response('Ks')
    f = np.trapezoid(thermal(w,600)*r/w,w) / np.trapezoid(r/w,w)
    frac = f/(reference('Ks')*10.**(-.4*10.63))
    factor = 1./(1.-frac*ratio/(p-ratio))
    return frac, factor


def candidate(q, release, short=False):
    a = q[(q.release==release)&(q.det==6)].sort_values('mjd')
    if short:
        j = np.rint(np.linspace(0,len(a)-1,min(len(a),18))).astype(int)
        a = a.iloc[j]
    return control.within(a[a.accepted].copy(),6)


def load():
    d = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    assert (d.release=='dr1').all() and (d.det==6).all()
    b = pd.read_csv(REPO/'secondary'/'photometry.csv',dtype={'id':str})
    q = d[d.accepted].copy()
    n = control.within(q,6).groupby('id').size()
    v = q[q.id.isin(n[n>=control.MINIMUM].index)].copy()
    assert v.id.nunique()>=10
    checks = pd.read_csv(ROOT/'gaia.csv',dtype={'id':str}).set_index('id')
    mags = pd.read_csv(ROOT/'reference.csv',dtype={'id':str}).set_index('id')
    mags['RP4'] = checks.phot_rp_mean_mag
    closest = standards().iloc[1:11].id
    xp = pd.read_csv(ROOT/'spectral_distances.csv',dtype={'id':str})
    subsets = {'main': v.id.unique(), 'clean': checks.index[checks.two_mass_clean],
               'near': closest, 'spectrum': xp.loc[xp.closest_10,'id']}
    return v,b,mags,subsets


def evaluate(q, predict, anchor):
    w = q.wave.to_numpy()
    base = predict(w)
    f = q.mJy.to_numpy()
    excess = thermal(w,600)
    if anchor.startswith('Ks'):
        fraction, factor = forecast600()
        excess = factor*(excess-base*fraction)
    return dict(n=len(q),median_um=np.median(w),ratio=np.median(f/base),
                predicted600=np.median(1.+excess/base), injected=np.median((f+excess)/base),
                predicted_mJy=np.median(base), residual_mJy=np.median(f-base),
                expected600_mJy=np.median(excess))


def run():
    controls,b,mags,subsets = load()
    out, omitted, curves = [], [], []
    for mode, ids in subsets.items():
        anchors = ['RPmag','Ksmag']
        if mode=='main':
            anchors.extend(['RP4','RP_W2_pred','Ks_W2_pred','Gmag','Jmag','Hmag'])
        for anchor in anchors:
            x = mags[anchor]
            v = controls[controls.id.isin(ids)].copy()
            v['mJy'] = v.flux*10**(.4*(v.id.map(x)-x[B]))
            if v.mJy.isna().any():
                # The H-band sensitivity check can contain an upper limit.
                v = v[v.mJy.notna()].copy()
            if v.id.nunique()<4:
                continue
            ref = control.spectrum(v,6)
            a = []
            for name,g in v.groupby('id'):
                other = control.spectrum(v[v.id!=name],6)
                q = control.within(g,6)
                values = evaluate(q,other,anchor)
                for release in ['dr1','qr3']:
                    w = candidate(b, release)
                    values['target_without_'+release] = np.median(w.flux/other(w.wave))
                a.append(dict(mode=mode,anchor=anchor,id=name,**values))
            omitted.extend(a)
            u = pd.DataFrame(a)
            for release in ['dr1','qr3']:
                for short in ([False,True] if mode=='main' and anchor in ['RPmag','Ksmag'] else [False]):
                    q = candidate(b,release,short)
                    if len(q)<control.MINIMUM:
                        continue
                    q['mJy'] = q.flux
                    values = evaluate(q, ref, anchor)
                    score = values['ratio']
                    jack = u['target_without_'+release]
                    out.append(dict(mode=mode,anchor=anchor,release=release,subsample=short,
                            controls=len(u),**values,loo_median=u.ratio.median(),loo_mad=mad(u.ratio),
                            lowest=u.ratio.min(),highest=u.ratio.max(),high_rank=1+(u.ratio>=score).sum(),
                            as_low_injected=(u.injected<=score).sum(),above_all_injected=(u.injected>u.ratio.max()).sum(),
                            jackknife_low=jack.min() if not short else np.nan,
                            jackknife_high=jack.max() if not short else np.nan))
            if mode=='main' and anchor in ['RPmag','Ksmag']:
                w = np.linspace(4.45,4.98,120)
                curves.append(pd.DataFrame(dict(anchor=anchor,micron=w,f_mJy=ref(w),add600_mJy=thermal(w,600))))
    result = pd.DataFrame(out)
    save(pd.DataFrame(omitted), 'omitted.csv')
    save(result, 'comparison.csv')
    save(pd.concat(curves,ignore_index=True), 'templates.csv')
    print(result[['mode','anchor','release','subsample','controls','n','ratio','predicted600','loo_mad',
                  'high_rank','as_low_injected']].round(5).to_string(index=False))


if __name__ == '__main__':
    run()
