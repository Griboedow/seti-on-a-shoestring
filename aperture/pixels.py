"""Difference images for fixed direct and four-cadence Kepler-27 predictions."""
from get import *
import sys
sys.path.insert(0,str(ROOT.parent/'relay'))
import model as survey

COEFF=pd.read_csv(ROOT.parent/'nodes'/'test'/'k27_coefficients.csv')
LEADS=[(10,3),(15,10)]
PLAN=survey.PLANETS[survey.PLANETS.kepid==KIC]
SPLIT=lambda n:'early' if n<9 else 'late'

def save(rows,name):
    pd.DataFrame(rows).to_csv(ROOT/name,index=False,float_format='%.12g')

def highpass(v,mask):
    z=pd.DataFrame(np.where(mask[:,None],v,np.nan))
    return (z-z.rolling(49,center=True,min_periods=7).median()).to_numpy()

def mad(x,axis=0):
    return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x,axis=axis,keepdims=True)),axis=axis)

def controls(q,coeff):
    # Learn detector motion on dates separate from the direct and displaced windows.
    train=q.good.copy()
    train[coeff.index0.to_numpy()]=False
    return train

def stamp(q):
    with fits.open(path(q.number)) as f:
        d=f[1].data
        a=f[2].data
        pix=(a&1)>0
        ap=(a[pix]&2)>0
        ids=d['CADENCENO'].astype(int)-d['CADENCENO'][0]
        assert len(q.t)==ids[-1]+1
        flux=np.full((len(q.t),pix.sum()),np.nan)
        flux[ids]=d['FLUX'][:,pix]
        unit=np.full(len(q.t),False)
        unit[ids]=(d['QUALITY']==0)&np.isfinite(d['TIME'])
        assert np.all(unit[q.good])
        np.testing.assert_allclose(q.t[ids[unit[ids]]],d['TIME'][unit[ids]],atol=1.e-7,rtol=0.)
        sap=flux[:,ap].sum(axis=1)
        error=np.abs(sap[q.good]-q.fields['SAP_FLUX'][q.good])
        assert np.isfinite(error).all() and np.nanmax(error)<.01
        cadence=d['CADENCENO'][0]+np.arange(len(q.t))
    return flux,ap,pix,unit,cadence,error

def design(q,flux,train,ap):
    # Fit the response of the *shape* to pointing, after dividing by total stamp flux.
    # This leaves an independent column for true throughput changes.
    counted=flux.sum(axis=1)
    ref=np.nanmedian(flux[train],axis=0)
    fraction=highpass(flux/counted[:,None],train)
    motion=highpass(np.stack([q.fields['POS_CORR1'],q.fields['POS_CORR2']],axis=1),train)
    use=train&np.isfinite(fraction).all(axis=1)&np.isfinite(motion).all(axis=1)
    norm=mad(motion[use])
    assert np.min(norm)>0.
    use&=(abs(motion/norm)<6.).all(axis=1)
    # First-order shifts redistribute light across the stamp.
    deriv=np.linalg.lstsq(motion[use],fraction[use],rcond=None)[0]*ref.sum()
    A=np.stack([ref/1.e6,np.ones(len(ref)),*deriv],axis=1)
    noise=mad(highpass(flux,train))
    assert np.isfinite(noise).all() and min(noise)>0.
    inv=np.linalg.pinv(A/noise[:,None])/noise
    np.testing.assert_allclose(inv@A,np.eye(4),atol=1.e-7)
    return A,inv,noise

def fit(image,A,inv,noise,ap):
    params=inv@image
    f0=A[ap,0].sum()
    def fraction(x):return x[ap].sum()/f0
    star,sky,dx,dy=params
    motion=A[:,2:]@params[2:]
    resid=image-A@params
    norm=lambda z:np.linalg.norm(z/noise)
    align=np.sum(A[:,0]*image/noise**2)/max(norm(image)*norm(A[:,0]),1.e-12)
    return dict(aperture_ppm=fraction(image),star_ppm=star,sky_ppm=fraction(sky*A[:,1]),
        motion_ppm=fraction(motion),residual_ppm=fraction(resid),sky_per_pixel=sky,
        dx=dx,dy=dy,shape_cosine=align,stamp_ppm=image.sum()/A[:,0].sum(),
        outside_ppm=image[~ap].sum()/A[~ap,0].sum(),fit_error=norm(resid))

def transit_control(q,flux,unit):
    # Fold the deeper b and c events with an independently interpolated continuum.
    panels=[]
    ok=unit&np.isfinite(flux).all(axis=1)
    for p in PLAN.itertuples():
        if p.kepler_name not in ('Kepler-27 b','Kepler-27 c'):continue
        P=p.koi_period
        dur=p.koi_duration/24.
        for n in np.arange(np.ceil((q.t.min()-p.koi_time0bk)/P),np.floor((q.t.max()-p.koi_time0bk)/P)+1):
            t0=p.koi_time0bk+n*P
            delta=(q.t-t0)/dur
            use=ok.copy()
            for other in PLAN.itertuples():
                if p.kepoi_name==other.kepoi_name:continue
                dist=abs((q.t-other.koi_time0bk+.5*other.koi_period)%other.koi_period-.5*other.koi_period)
                use&=dist>other.koi_duration/24.+survey.CADENCE
            left=use&(delta>=-2)&(delta<-.85)
            right=use&(delta<=2)&(delta>.85)
            mid=use&(np.abs(delta)<.3)
            if min(mid.sum(),left.sum(),right.sum())<3:continue
            u=(delta[mid].mean()-delta[left].mean())/(delta[right].mean()-delta[left].mean())
            base=(1-u)*flux[left].mean(axis=0)+u*flux[right].mean(axis=0)
            panels.append(base-flux[mid].mean(axis=0))
    return panels

def references(res,coef,inv,ap,A):
    g=coef[coef.direct>0]
    weighted=g.direct.values/g.direct.sum()
    i=g.index0.to_numpy()
    idx=i-i.min()+np.arange(len(res)-np.ptp(i))[:,None]
    idx=idx[(abs(idx[:,0]-i.min())>np.ptp(i))&np.isfinite(res[idx]).all(axis=(1,2))]
    obs=weighted@res[i]
    ctrl=np.einsum('k,ikj->ij',weighted,res[idx])
    test=ctrl@inv[0]
    sap=ctrl[:,ap].sum(axis=1)/A[ap,0].sum()
    assert len(test)>50
    return dict(n_comp=len(test),sigma_star=mad(test),p_star=(1+(test>=obs@inv[0]).sum())/(1+len(test)),
                sigma_aperture=mad(sap),p_aperture=(1+(sap>=obs[ap].sum()/A[ap,0].sum()).sum())/(1+len(test)))

def run():
    frames=[]
    images=[]
    events=[]
    sums=[]
    transit=[]
    injections=[]
    for q in survey.load(KIC,'early')+survey.load(KIC,'late'):
        flux,ap,pix,unit,cad,err=stamp(q)
        coeff=COEFF[COEFF.quarter==q.number]
        assert np.array_equal(cad[coeff.index0],coeff.cadenceno)
        train=controls(q,coeff)
        A,inv,noise=design(q,flux,train,ap)
        res=highpass(flux,q.good)
        panels=transit_control(q,flux,unit)
        frames.append(dict(quarter=q.number,good=q.good.sum(),n_ap=ap.sum(),n_pix=len(ap),max_sap_error=err.max(),
                     relative_sap_error=err.max()/np.median(q.fields['SAP_FLUX'][q.good]),n_transits=len(panels),
                     fraction=A[ap,0].sum()/A[:,0].sum(),star_rate=A[ap,0].sum()*1e6))
        if panels:
            img=np.mean(panels,axis=0)
            transit.append(dict(quarter=q.number,n=len(panels),**fit(img,A,inv,noise,ap)))
        for eid,g in coeff.groupby('episode'):
            keys=dict(quarter=q.number,split=SPLIT(q.number),episode=eid)
            direct=g[g.direct>0]
            idx=direct.index0.to_numpy()
            w=direct.direct.to_numpy()
            amount=w.sum()
            z=direct.direct.values@res[idx]/amount
            control=g.contrast.values@res[g.index0]/amount
            assert np.isfinite(z).all() and np.isfinite(control).all()
            norm=survey.residual(q)[1]
            for label,a in [('direct',z),('contrast',control)]:
                extra=references(res,g,inv,ap,A) if label=='direct' else {}
                out=fit(a,A,inv,noise,ap)
                events.append(dict(**keys,component=label,start=direct.bkjd.min(),end=direct.bkjd.max(),count=len(idx),
                    weight=amount,relative_noise_ppm=norm/A[ap,0].sum(),**out,**extra))
                params=inv@a
                for l,(y,x) in enumerate(np.argwhere(pix)):
                    images.append(dict(**keys,component=label,x=x,y=y,aperture=ap[l],median=A[l,0]*1.e6,
                        uncertainty=noise[l],measured=a[l],star=A[l,0]*params[0],background=params[1],
                        motion=A[l,2:]@params[2:],transit=np.mean(panels,axis=0)[l] if panels else np.nan))
            for amp in [500.,1500.]:
                # Insert into the images before estimating the 49-cadence medians.
                plus=flux.copy()
                plus[idx]+=amp*w[:,None]*A[:,0]
                delta=highpass(plus,q.good)-res
                trial=w@delta[idx]/amount
                injected=amp*(w@w)/amount
                details=fit(trial,A,inv,noise,ap)
                injections.append(dict(**keys,peak_ppm=amp,expected_ppm=injected,star=details['star_ppm'],
                        aperture=details['aperture_ppm'],response=details['star_ppm']/injected))
        print(q.number,len(panels),len(coeff),flush=True)
    save(events,'events.csv')
    save(images,'images.csv')
    save(frames,'pixel_checks.csv')
    save(transit,'transits.csv')
    save(injections,'injections.csv')
    d=pd.DataFrame(events)
    assert len(d)==42
    for (split,component),h in d.groupby(['split','component']):
        for name,drop in [('none',[]),('Q10 peak',[3]),('Q15 peak',[10]),('both',[3,10])]:
            if split=='early' and drop:continue
            a=h[~h.episode.isin(drop)]
            w=a.weight/a.relative_noise_ppm
            detail={field:np.average(a[field],weights=w) for field in
                    ('star_ppm','motion_ppm','sky_ppm','aperture_ppm','stamp_ppm','outside_ppm')}
            sums.append(dict(split=split,component=component,omit=name,n=len(a),**detail))
    save(sums,'omit.csv')
    print(d[(d.split=='late')&(d.component=='direct')][['quarter','episode','start','aperture_ppm','star_ppm',
           'p_star','motion_ppm','sky_ppm','shape_cosine']].round(4).to_string(index=False))
if __name__=='__main__':run()
