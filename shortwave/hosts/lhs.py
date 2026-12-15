"""Compare LHS 1817 with similar M stars and test direct white-dwarf light."""
import json
import numpy as np
import pandas as pd
from astropy.constants import M_sun,R_sun,G
from images import ROOT,LHS

def run():
    d=pd.read_csv(ROOT/'scores.csv')
    r=d[d.id==LHS].iloc[0]
    p=d[d.primary&(d.w2mpro>7)&(d.w2sigmpro<.06)].copy()
    checks=[]
    for col in ['bp_rp','GK','MG']:
        q=p.iloc[np.argsort(abs(p[col]-r[col]).values)[:35]]
        for u in ['Ksmag','w2mpro']:
            for v in ['w2mpro','w3mpro','w4mpro']:
                if u==v:
                    continue
                y=q[u]-q[v]
                checks.append(dict(match=col,low=q[col].min(),high=q[col].max(),band1=u,band2=v,
                              color=r[u]-r[v],median=y.median(),delta=r[u]-r[v]-y.median(),
                              scatter=1.4826*np.median(np.abs(y-y.median()))))
    c=pd.DataFrame(checks)
    c.to_csv(ROOT/'lhs_colors.csv',index=False,float_format='%.8g')
    # O'Brien et al. (2026), Table 3. Use a representative white-dwarf mass
    # in the reported 0.5 to 1.11 solar mass interval and the nominal log g.
    radius=np.sqrt(G.value*.6*M_sun.value/1e6)/R_sun.value
    ratio={}
    for w in [4.6,12,22]:
        ratio[w]=(radius/.29)**2*np.expm1(14387.77/(w*3220))/np.expm1(14387.77/(w*6300))
    # Compare an added smooth component with the empirical photosphere. The
    # normalization is relative to unmodified Ks. Treat this as a colour test.
    model=pd.read_csv(ROOT.parents[1]/'infrared'/'model_colors.csv')
    x=c[(c.match=='bp_rp')&(c.band1=='Ksmag')].sort_values('band2')
    colors=model[['W2-W2','W3-W2','W4-W2']].to_numpy()
    observed=np.array([r.w2mpro,r.w3mpro,r.w4mpro])
    expected=r.Ksmag-x['median'].to_numpy()
    err=np.maximum(x.scatter.to_numpy(),np.sqrt(np.array([r.w2sigmpro,r.w3sigmpro,r.w4sigmpro])**2+
                                                r.e_Ksmag**2+.03**2))
    extra=10**(-.4*observed)-10**(-.4*expected)
    template=10**(-.4*(colors-colors[:,1,None]))
    model_mag=-2.5*np.log10(10**(-.4*expected)+template*extra[1])
    residual=(model_mag-observed)/err
    best=np.argmin(abs(residual[:,2]))
    temp=float(model.T_K.iloc[best])
    bb_radius=(278.3/temp)**2*np.sqrt(.008)
    test=pd.DataFrame(dict(T_K=model.T_K,W2_pred=model_mag[:,0],W4_pred=model_mag[:,2],
                           W2_scaled=residual[:,0],W4_scaled=residual[:,2]))
    neo=pd.read_csv(ROOT/'neowise.csv')
    late_mag=neo.loc[neo.track&neo.clean,'w2mpro'].median()
    test['fraction_late_W2']=(10**(-.4*model_mag[:,0])-10**(-.4*expected[0]))/10**(-.4*late_mag)
    test.to_csv(ROOT/'thermal_check.csv',index=False,float_format='%.8g')
    epochs=[]
    for yr in [2010.5,2026.5,2030.]:
        ra=r.RA_ICRS+(yr-2016)*r.pmRA/3.6e6/np.cos(np.radians(r.DE_ICRS))
        dec=r.DE_ICRS+(yr-2016)*r.pmDE/3.6e6
        epochs.append(dict(epoch=yr,ra=ra,dec=dec,motion_arcsec=(yr-2010.5)*r.mu))
    f=pd.read_csv(ROOT/'visits.csv')
    summary=[]
    for (name,phase),g in f[f.use].groupby(['name','phase']):
        summary.append(dict(name=name,phase=int(phase),n=len(g),east=g.de.median(),north=g.dn.median(),
                            std_east=g.de.std(),std_north=g.dn.std()))
    out=dict(assumed_wd_radius_solar=radius,wd_fraction_of_M_star=ratio,
             extra_over_photosphere=(extra/10**(-.4*expected)).tolist(),observed=observed.tolist(),
             expected=expected.tolist(),errors=err.tolist(),two_band_T_K=temp,
             radius_black_grains_au=bb_radius,model_at_chosen_T=model_mag[best].tolist(),
             predicted_positions=epochs,centroids=summary)
    (ROOT/'lhs_summary.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    run()
