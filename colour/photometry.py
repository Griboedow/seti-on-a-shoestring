"""Repeat native-pixel SPHEREx photometry identically for the target and comparison stars."""
from collect import *
from astropy.coordinates import get_body_barycentric
from astropy.wcs import WCS
from astropy.time import Time
from scipy.optimize import least_squares
from scipy.ndimage import spline_filter
from astropy import log
sys.path.insert(0,str(ROOT.parent/'binary'))
from fit import response
log.setLevel('WARNING')
def position(t,tc):
    a,d=np.deg2rad([t.RA_ICRS,t.DE_ICRS])
    pv=get_body_barycentric('earth',tc).xyz.to_value('au')
    p0=np.array([[-np.sin(a),np.cos(a),0],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)]])
    delta=np.array([t.pmRA,t.pmDE])*(tc.jyear-2016.)-t.Plx*(p0@pv)
    return np.array([t.RA_ICRS,t.DE_ICRS])+delta/[np.cos(d)*3.6e6,3.6e6]
def measure(r,t):
    p=ROOT.parent/'binary'/'scratch'/(r.key+'.fits') if r.id==ID else file_for(r)
    with fits.open(p) as h:
        hdr=h['IMAGE'].header
        assert hdr['TIMESYS']=='UTC' and hdr['BUNIT']=='MJy / sr'
        tc=Time(hdr['MJD-AVG'],format='mjd',scale='utc')
        ra,dec=position(t,tc)
        w=WCS(hdr,h).celestial
        x,y=w.all_world2pix([[ra,dec]],0)[0]
        wave,bw=WCS(hdr,h,key='W').wcs_pix2world([[x,y]],0)[0]
        a=w.all_pix2world([[x+1,y],[x,y+1]],0)-[ra,dec]
        a[:,0]=(a[:,0]+180)%360-180
        factor=abs(np.linalg.det(np.deg2rad(a)*np.array([np.cos(np.deg2rad(dec)),1.])))*1.e9
        e=h['EPSF'].data
        j=np.argmin((e['XCENTER']-(x+1-hdr['CRPIX1A']))**2+(e['YCENTER']-(y+1-hdr['CRPIX2A']))**2)
        assert e['EPSF'][j].shape==(33,33) and h['EPSF'].header['OVSMPX']==5
        profile=spline_filter(e['EPSF'][j].astype(float),order=3)
        yy,xx=np.indices(h['IMAGE'].data.shape)
        crop=np.hypot(xx-x,yy-y)<=3.55
        d=h['IMAGE'].data[crop].astype(float)*factor
        s2=h['VARIANCE'].data[crop].astype(float)*factor**2
        flags=h['FLAGS'].data[crop].astype('i8')
        ok=np.isfinite(d)&np.isfinite(s2)&(s2>0)&((flags&~(1<<21))==0)
        xy=np.array([xx[crop]-x,yy[crop]-y])[:,ok]
    q=dict(key=r.key,id=r.id,det=r.det,obs_id=r.obs_id,release=r.release,mjd=tc.mjd,wave=wave,
        x=x,y=y,n_good=int(ok.sum()),n_total=int(crop.sum()),bandwidth=bw,accepted=False)
    initial=response(xy,np.zeros(2),profile)
    q['retained']=initial.sum()
    if len(initial)<23 or initial.sum()<.8:return q
    flux=d[ok];noise=np.sqrt(s2[ok])
    scene=np.array([np.ones(len(flux)),xy[0],xy[1]]).T
    # Fit the centroid, amplitude and tilted local background jointly with
    # robust pixel weights. Independent of the wider, multi-source fit.
    m0=np.column_stack([initial,scene])
    guess=np.linalg.lstsq(m0/noise[:,None],flux/noise,rcond=None)[0]
    def residual(z):
        return (flux-z[2]*response(xy,z[:2],profile)-scene@z[3:])/noise
    fit=least_squares(residual,np.r_[0.,0.,guess],x_scale='jac',loss='soft_l1',f_scale=3,
            bounds=([-.6,-.6,*([-np.inf]*4)],[.6,.6,*([np.inf]*4)]),max_nfev=40)
    v=fit.x
    model=response(xy,v[:2],profile)
    resid=residual(v)
    scatter=1.4826*np.median(abs(resid-np.median(resid)))
    cov=np.linalg.pinv(fit.jac.T@fit.jac)
    snr=v[2]/np.sqrt(cov[2,2])
    q.update(flux=v[2],mJy=v[2]*10**(.4*(t.Ksmag-8.176)),snr=snr,dx=v[0],dy=v[1],
        core=model.sum(),scatter=scatter,sky=v[3],chi2=np.sum(resid**2)/(len(flux)-6),
        accepted=bool(fit.success and model.sum()>.90 and np.max(abs(v[:2]))<.45 and scatter<4 and snr>30))
    return q
def go(target_only=False):
    c=stars().set_index('id')
    b=pd.read_csv(ROOT.parent/'binary'/'selection.csv');b=b[b.det>=5].copy()
    b['id']=ID
    if not target_only:
        g=plan();g['release']='dr1'
        b=pd.concat([b,g],ignore_index=True)
    loc=SCR/'fits'
    loc.mkdir(exist_ok=True)
    failed=set()
    while True:
        wait=0
        for r in b.itertuples():
            p=loc/(r.key+'.json')
            if p.exists() or r.key in failed:continue
            if not ((ROOT.parent/'binary'/'scratch' if r.id==ID else SCR)/(r.key+'.fits')).exists():
                wait+=1
                continue
            try:
                z=measure(r,c.loc[r.id])
                p.write_text(json.dumps(z))
                print(now(),r.key,r.det,z['accepted'],round(z.get('mJy',0),2),flush=True)
            except Exception:
                import traceback
                traceback.print_exc()
                failed.add(r.key)
        if not wait or '--watch' not in sys.argv or datetime.now(timezone.utc)>datetime(2026,12,16,0,10,tzinfo=timezone.utc):break
        time.sleep(120)
    data=[json.loads((loc/(k+'.json')).read_text()) for k in b.key if (loc/(k+'.json')).exists()]
    if len(data)==len(b) and not target_only:pd.DataFrame(data).to_csv(ROOT/'photometry.csv',index=False)
    print('Processed',len(data),'of',len(b),flush=True)
if __name__=='__main__':go('--target' in sys.argv)
