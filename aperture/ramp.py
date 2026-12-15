"""Post-selection test of asymmetric median windows on a sloping stellar signal."""
from pixels import *

def linear(y,mask,idx,exclude=None):
    n=len(y)
    yy=[]
    slope=[]
    skew=[]
    for i in idx:
        x=np.arange(max(0,i-24),min(n,i+25))
        ok=mask[x]&np.isfinite(y[x]).all(axis=1)
        if exclude is not None:ok&=~exclude[x]
        grid=x[ok]-i
        if len(grid)<7:
            yy.append(np.full(y.shape[1],np.nan))
            slope.append(yy[-1])
            skew.append(np.nan)
            continue
        level,trend=np.linalg.lstsq(np.c_[np.ones(len(grid)),grid],y[x[ok]],rcond=None)[0]
        yy.append(y[i]-level)
        slope.append(trend)
        skew.append(np.median(grid))
    return np.array(yy),np.array(slope),np.array(skew)

def run():
    events=[]
    checks=[]
    samples=[]
    for q in survey.load(KIC,'early')+survey.load(KIC,'late'):
        flux,ap,pix,unit,cad,err=stamp(q)
        coeff=COEFF[COEFF.quarter==q.number]
        if coeff.empty:continue
        train=controls(q,coeff)
        A,inv,noise=design(q,flux,train,ap)
        med=highpass(flux,q.good)
        sap=q.fields['SAP_FLUX']
        center=A[ap,0].sum()
        # Compare reductions in electron rates, with the original aperture and template fixed.
        for eid,g in coeff.groupby('episode'):
            keys=dict(quarter=q.number,split=SPLIT(q.number),episode=eid)
            i=g.index0.to_numpy()
            loc=g.direct.to_numpy()>0
            idx=i[loc]
            w=g.direct.to_numpy()[loc]
            linear_resid,deriv,skew=linear(flux,q.good,i)
            omit=np.zeros_like(q.good)
            omit[idx]=True
            held,_,_=linear(flux,q.good,idx,omit)
            # If flux is locally a pure linear ramp, its residual from the median is exact.
            expected=-deriv*skew[:,None]
            for label,values in [('direct',g.direct.to_numpy()),('contrast',g.contrast.to_numpy())]:
                h=dict(**keys,component=label)
                for key,arr in [('median',med[i]),('line',linear_resid),('slope_prediction',expected)]:
                    result=fit(values@arr/w.sum(),A,inv,noise,ap)
                    for metric in ['aperture_ppm','star_ppm','motion_ppm','sky_ppm','shape_cosine']:
                        h[key+'_'+metric]=result[metric]
                if label=='direct' and np.isfinite(held).all():
                    result=fit(w@held/w.sum(),A,inv,noise,ap)
                    h['exclude_star_ppm']=result['star_ppm']
                    h['exclude_aperture_ppm']=result['aperture_ppm']
                events.append(h)
            if (q.number,eid) in LEADS:
                around=np.arange(idx[0]-28,idx[-1]+29)
                lin,rate,off=linear(flux,q.good,around)
                for j,k in enumerate(around):
                    samples.append(dict(**keys,bkjd=q.t[k],cadence=cad[k],good=q.good[k],inside=omit[k],
                        flux=sap[k],stamp=flux[k].sum(),background=q.fields['SAP_BKG'][k],quality=q.fields['SAP_QUALITY'][k],
                        median_star_ppm=inv[0]@med[k],linear_star_ppm=inv[0]@lin[j] if q.good[k] else np.nan,
                        slope_star_ppm=inv[0]@rate[j],time_bias=off[j],prediction=-off[j]*(inv[0]@rate[j])))
            for amp in [500.,1500.]:
                # Hold the image template fixed, inject before fitting the baseline.
                injected=flux.copy()
                injected[idx]+=amp*w[:,None]*A[:,0]
                r=linear(injected,q.good,idx)[0]-linear_resid[loc]
                ans=fit(w@r/w.sum(),A,inv,noise,ap)
                checks.append(dict(**keys,peak=amp,response=ans['star_ppm']/(amp*(w@w)/w.sum())))
    a=pd.DataFrame(events)
    b=pd.read_csv(ROOT/'events.csv')
    np.testing.assert_allclose(a.median_star_ppm,b.star_ppm,atol=1.e-6)
    save(events,'trend_checks.csv')
    save(samples,'neighbourhood.csv')
    save(checks,'line_response.csv')
    print(a[(a.split=='late')&(a.component=='direct')][['quarter','episode','median_star_ppm','line_star_ppm',
        'slope_prediction_star_ppm','exclude_star_ppm']].round(1).to_string(index=False))
    for (split,component),group in a.groupby(['split','component']):
        h=b.loc[group.index]
        v=h.weight/h.relative_noise_ppm
        print(split,component,np.average(group[['median_star_ppm','line_star_ppm','slope_prediction_star_ppm']],
                                         axis=0,weights=v).round(2))
    print('Linear response',pd.DataFrame(checks).response.describe().round(3))
if __name__=='__main__':run()
