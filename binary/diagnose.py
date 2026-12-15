"""Sensitivity of the background and phase results to mask coverage and ePSF models."""
from phase_check import *
from spatial import augment,summarize
def strict(d):
    return (d.core>.97)&(d.old_core>.97)&(d.robust_scale<2)&(d.dx.abs()<.3)&(d.dy.abs()<.3)
def diagnostics():
    rows=[];detectors=[]
    for reduction in ['fits','neighbor','wings']:
        d=pd.read_csv(ROOT/f'{reduction}.csv')
        d=prepare(d)
        for det,obs in d.groupby('det'):
            if not len(obs):continue
            noise=obs[obs.west_mJy>0]
            for label,cut in [('all',np.ones(len(obs),bool)),('strict',strict(obs))]:
                g=obs[cut]
                if len(g)<8:continue
                a=augment(g)
                s=summarize(a,reduction)[0]
                detectors.append(dict(cut=label,wave_lo=g.wave.min(),wave_hi=g.wave.max(),
                    core_median=g.core.median(),star_shift_med=np.hypot(g.dx,g.dy).median(),
                    max_star_shift=np.hypot(g.dx,g.dy).max(),signal_to_noise=g.signal_to_noise.median(),
                    mean_shift_spectral=(g.epsf_wave-g.wave).mean(),
                    bright_mJy=g.star_mJy.median(),west_mJy=g.west_mJy.median(),
                    east_mJy=g.east_mJy.median(),flagged_mJy=g.flagged_mJy.median() if 'flagged_mJy' in g else np.nan,**s))
                for source in ['star','west','ratio']:
                    v=g if source=='star' else g[g.west_mJy>0]
                    if len(v)<8:continue
                    y={'star':v.star_mJy,'west':v.west_mJy,'ratio':v.star_mJy/v.west_mJy}[source].to_numpy()
                    for method in ('channel','smooth'):
                        z=fit(v,np.log(y),method)
                        if z:rows.append(dict(reduction=reduction,detector=det,cut=label,source=source,mode=method,**z))
    res=pd.DataFrame(rows)
    res.to_csv(ROOT/'phase_checks.csv',index=False)
    t=pd.DataFrame(detectors)
    t.to_csv(ROOT/'position_checks.csv',index=False)
    print(t[['reduction','detector','cut','n','old_minus_ring','model582','model400','grid_max_pct']].round(4).to_string(index=False))
    print(res[(res.detector==6)&(res.source=='star')][['reduction','cut','mode','n','coefficient','se_cluster','phase_min','phase_max']].round(5).to_string(index=False))
if __name__=='__main__':diagnostics()
