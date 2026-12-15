"""Repeat the single-source fit after adding a red image at a fixed sky offset."""
from centres import np,pd,sys,fits,ROOT,SCR,ID,files,read,save,path,add_sky,visits,combine
from scipy.optimize import least_squares
from scipy.ndimage import spline_filter
sys.path.insert(0,str(ROOT.parent/'colour'))
from photometry import response
import spectrum

def prepare(r):
    with fits.open(path(r),memmap=False) as h:
        x,y=r.x,r.y
        hdr=h['IMAGE'].header
        e=h['EPSF'].data
        j=np.argmin((e['XCENTER']-(x+1-hdr['CRPIX1A']))**2+(e['YCENTER']-(y+1-hdr['CRPIX2A']))**2)
        psf=spline_filter(e['EPSF'][j].astype(float),order=3)
        yy,xx=np.indices(h['IMAGE'].data.shape)
        crop=np.hypot(xx-x,yy-y)<=3.55
        factor=np.deg2rad(r.pixel/3600.)**2*1.e9
        d=h['IMAGE'].data[crop].astype(float)*factor
        s2=h['VARIANCE'].data[crop].astype(float)*factor**2
        flags=h['FLAGS'].data[crop].astype('i8')
        ok=np.isfinite(d)&np.isfinite(s2)&(s2>0)&((flags&~(1<<21))==0)
        xy=np.array([xx[crop]-x,yy[crop]-y])[:,ok]
    assert ok.sum()==r.n_good
    noise=np.sqrt(s2[ok])
    scene=np.array([np.ones(len(noise)),xy[0],xy[1]]).T
    m0=np.column_stack([response(xy,np.zeros(2),psf),scene])
    original=np.array([r.dx,r.dy])
    inv=np.linalg.inv([[r.xe,r.xn],[r.ye,r.yn]])
    def refit(strength,offset):
        flux=d[ok]+strength*r.flux*response(xy,original+offset@inv,psf)
        def residual(v):
            return (flux-v[2]*response(xy,v[:2],psf)-scene@v[3:])/noise
        guess=np.linalg.lstsq(m0/noise[:,None],flux/noise,rcond=None)[0]
        fit=least_squares(residual,np.r_[0.,0.,guess],x_scale='jac',loss='soft_l1',f_scale=3,
                bounds=([-.6,-.6,*([-np.inf]*4)],[.6,.6,*([np.inf]*4)]),max_nfev=40)
        a=fit.x
        y=residual(a)
        snr=a[2]/np.sqrt(np.linalg.pinv(fit.jac.T@fit.jac)[2,2])
        good=bool(fit.success and response(xy,a[:2],psf).sum()>.90 and np.max(abs(a[:2]))<.45
                and 1.4826*np.median(abs(y-np.median(y)))<4 and snr>30.)
        return *a[:2],a[2]/r.flux,good
    return refit

def cases():
    yield 0.,0.
    for rho in [1.,3.,6.]:
        for theta in range(0,360,45):yield rho,float(theta)

def simulate(q):
    levels=read('../edge/thresholds.csv').set_index('epoch').contrast
    tests=list(cases())
    records=[]
    for j,r in enumerate(q[q.red].itertuples(),1):
        fit=prepare(r)
        x,y,z,ok=fit(0.,np.zeros(2))
        assert ok
        np.testing.assert_allclose([x,y,z],[r.dx,r.dy,1.],rtol=0.,atol=2.e-5)
        for rho,theta in tests:
            rad=np.deg2rad(theta)
            u=rho*np.array([np.cos(rad),np.sin(rad)])
            dx,dy,f,passed=fit(levels[r.release],u)
            records.append(dict(key=r.key,rho=rho,angle=theta,dx=dx,dy=dy,f=f,passed=passed))
        if j%40==0:print(j,flush=True)
    table=pd.DataFrame(records)
    save(table,'scratch/refits.csv')
    return table

def amplitudes(q):
    v=q.groupby(['id','release','red']).ratio.median().unstack()
    return (v[True]/v[False]-1.).unstack()

def run():
    q=files().merge(read('wcs.csv'),on='key',validate='one_to_one')
    template=spectrum.spectrum(spectrum.pool(spectrum.data(),6),6,.045)
    q['ratio']=q.mJy/template(q.wave)
    ref=read('releases.csv').set_index('id')
    if '--reuse' in sys.argv:fitted=read('scratch/refits.csv')
    else:fitted=simulate(q)
    records=[]
    initial=amplitudes(q)
    for (rho,theta),group in fitted.groupby(['rho','angle']):
        v=q.copy().set_index('key')
        f=group.set_index('key')
        v.loc[f.index,['dx','dy']]=f[['dx','dy']]
        v.loc[f.index,'ratio']*=f.f
        v=v.drop(index=f.index[~f.passed]).reset_index()
        pair=combine(visits(add_sky(v)))[0].set_index('id')
        rise=(1.+amplitudes(v))/(1.+initial)-1.
        for ident,row in ref.iterrows():
            z=dict(id=ident,rho=rho,angle=theta,usable=ident in pair.index)
            if z['usable']:
                test=pair.loc[ident]
                null=ref.loc[(ref.index!=ident)&(ref.index!=ID)]
                z.update(sky=test.sky,detector=test.detector,rank=1+int((null.sky>=test.sky).sum()),
                       dr1=rise.loc[ident,'dr1'],qr3=rise.loc[ident,'qr3'])
            records.append(z)
    results=pd.DataFrame(records)
    save(results,'injections.csv')
    rows=[]
    for (rho,source),u in results.groupby(['rho',results.id.eq(ID)]):
        rows.append(dict(rho=rho,target=source,trials=len(u),usable=int(u.usable.sum()),
           first=int((u['rank']==1).sum()),median_score=u.sky.median(),
           dr1_median=u.dr1.median(),qr3_median=u.qr3.median()))
    out=pd.DataFrame(rows)
    save(out,'power.csv')
    print(out.round(5).to_string(index=False))
if __name__=='__main__':run()
