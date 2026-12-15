"""Independent motion test with SPHEREx detector ePSFs on native pixels."""
from acquire import ROOT,SCR,plan,file_for,now
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy import log
from scipy.ndimage import map_coordinates,spline_filter
from scipy.optimize import least_squares
import numpy as np,pandas as pd,sys,time,json
log.setLevel('WARNING')
# Two fixed AllWISE sources 32 and 34 arcseconds from the 2025 stellar position.
NEIGHBORS=np.array([[91.358820,60.820694],[91.394609,60.815556]])
EXTRA='--neighbor' in sys.argv
if EXTRA:
    # A fainter 2010 catalog entry has a W2 halo flag and is absent from
    # the bright comparison sample. Allow it an independent signed flux.
    NEIGHBORS=np.vstack([NEIGHBORS,[91.379098,60.819429]])
A=180*3600/np.pi
def pos(epoch,parallax=True):
    ra=91.375152542
    dec=60.819401064
    pm=np.array([.29018905752,-.78878176864])*(epoch-2016.)
    if parallax:
        p=get_body_barycentric('earth',Time(epoch,format='jyear')).xyz.to_value('au')
        a,d=np.deg2rad(ra),np.deg2rad(dec)
        pm-=.061426245*np.array([[-np.sin(a),np.cos(a),0],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)]])@p
    return np.array([ra,dec])+pm/np.array([np.cos(np.deg2rad(dec)),1.])/3600
def read(r):
    with fits.open(file_for(r)) as h:
        header=h['IMAGE'].header
        w=WCS(header,h).celestial
        time=Time(header['MJD-AVG'],format='mjd',scale='utc')
        current=pos(time.jyear)
        origin=pos(2010.5,False)
        sky=np.vstack([current,origin,NEIGHBORS])
        stars=w.all_world2pix(sky,0)
        x,y=stars[0]
        wave,width=WCS(header,h,key='W').wcs_pix2world([[x,y]],0)[0]
        pa=np.array([x+1-header['CRPIX1A'],y+1-header['CRPIX2A']])
        grid=h['EPSF'].data
        j=np.argmin((grid['XCENTER']-pa[0])**2+(grid['YCENTER']-pa[1])**2)
        profile=grid['EPSF'][j].astype(float)
        oversamp=h['EPSF'].header['OVSMPX']
        assert profile.shape==(33,33) and oversamp==5
        yy,xx=np.indices(h['IMAGE'].data.shape)
        choose=np.hypot(xx-x,yy-y)<=7.5
        area=(w.all_pix2world([[x+1,y],[x,y+1]],0)-current)*[np.cos(np.deg2rad(current[1])),1.]*3600.
        factor=abs(np.linalg.det(area))*1.e9/A**2
        # MJy/sr to mJy per pixel. The local background absorbs zodiacal light.
        data=h['IMAGE'].data[choose].astype(float)*factor
        variance=h['VARIANCE'].data[choose].astype(float)*factor**2
        flags=h['FLAGS'].data[choose].astype('i8')
        # Known catalog-source marking is not itself a detector defect.
        ok=(np.isfinite(data)&np.isfinite(variance)&(variance>0)&((flags&~(1<<21))==0))
        meta=dict(key=r.key,obs_id=r.obs_id,release=r.release,mjd=time.mjd,det=r.det,year=time.jyear,wave=wave,
             width=width,epsf=int(j),epsf_wave=float(grid['CWAVE'][j]),x=x,y=y,n_good=int(ok.sum()),n_total=len(ok),
             sep=float(np.hypot(*(stars[0]-stars[1]))),area=abs(np.linalg.det(area)),flags=int(np.bitwise_or.reduce(flags,initial=0)))
        points=np.array([xx[choose],yy[choose]],dtype=float)
        # Keep full stamp for flux normalization before applying the masks.
        return meta,points,stars,spline_filter(profile,order=3),ok,data,variance
def response(points,center,psf):
    coord=(points-center[:,None])*5.+16.
    a=map_coordinates(psf,coord[::-1],order=3,mode='constant',cval=0.,prefilter=False)
    return a*25.
def solve(points,stars,psf,ok,data,variance,robust=True):
    weight=1/np.sqrt(variance[ok])
    scene=[np.ones(ok.sum()),*(points[:,ok]-stars[0,:,None])/7.5]
    def design(offset,starlist=stars):
        images=[response(points,x+offset,psf)[ok] for x in starlist]
        return np.stack(images+scene,axis=1)
    def linear(m,d):
        return np.linalg.lstsq(m*weight[:,None],d*weight,rcond=1.e-10)[0]
    def residual(offset,d):
        m=design(offset)
        return (d-m@linear(m,d))*weight
    def refined(d):
        fit=least_squares(residual,[0.,0.],args=(d,),bounds=(-.6,.6),loss='soft_l1' if robust else 'linear',f_scale=3.,max_nfev=18)
        m=design(fit.x)
        coef=linear(m,d)
        if robust:
            # Huber reweighting in the linear amplitudes.
            for k in range(5):
                w=weight/np.sqrt(np.maximum(1.,np.abs((d-m@coef)*weight)/3.))
                coef=np.linalg.lstsq(m*w[:,None],d*w,rcond=1.e-10)[0]
        return fit.x,m,coef
    d=data[ok]
    shift,m,q=refined(d)
    denom=q[0]
    noise=np.sqrt(np.diag(np.linalg.pinv((m*weight[:,None]).T@(m*weight[:,None]))))
    r=(d-m@q)*weight
    # Positive injection repeats the centroid and nuisance fit. Source variance
    # remains unchanged. This tests deblending given the actual sampling.
    add=.034*denom
    offset2,m2,q2=refined(d+add*m[:,1])
    out=dict(dx=shift[0],dy=shift[1],star_mJy=q[0],fixed_mJy=q[1],west_mJy=q[2],east_mJy=q[3],err_mJy=noise[1],
             star_err=noise[0],fixed_frac=q[1]/denom,signal_to_noise=denom/noise[0],
             injection_recovery=(q2[1]-q[1])/add,reduced_chi2=np.sum(r*r)/(len(r)-len(q)-2),
             robust_scale=1.4826*np.median(abs(r-np.median(r))),core=m[:,0].sum(),old_core=m[:,1].sum())
    if EXTRA:out['flagged_mJy']=q[4]
    # Equal separation, 15 alternative angles and a position grid around the
    # old location. Keep the centroid fixed for these diagnostics.
    delta=stars[1]-stars[0]
    def fit_at(p):
        alt=m.copy()
        alt[:,1]=response(points,p+shift,psf)[ok]
        coef=linear(alt,d)
        for k in range(5):
            w=weight/np.sqrt(np.maximum(1.,np.abs((d-alt@coef)*weight)/3.))
            coef=np.linalg.lstsq(alt*w[:,None],d*w,rcond=1.e-10)[0]
        return coef[1]/denom
    for i,angle in enumerate(np.arange(16)*np.pi/8):
        rot=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
        out['ring%02d'%i]=fit_at(stars[0]+rot@delta)
    # Position errors defined parallel and perpendicular to the displacement.
    unit=delta/np.linalg.norm(delta)
    for i in range(-2,3):
        for j in range(-2,3):
            loc=stars[1]+.32*(unit*i+np.array([-unit[1],unit[0]])*j)
            out[f'grid_{i+2}_{j+2}']=fit_at(loc)
    return out
def one(r):
    meta,points,stars,psf,ok,data,variance=read(r)
    if ok.sum()<110 or min([response(points,p,psf)[ok].sum() for p in stars[:2]])<.90:
        meta.update(accepted=False,why='pixel mask or image edge')
        return meta
    val=solve(points,stars,psf,ok,data,variance)
    meta.update(val)
    accept=bool(val['signal_to_noise']>30 and max(abs(val['dx']),abs(val['dy']))<.45
             and val['core']>.90 and val['old_core']>.90 and val['robust_scale']<4
             and .85<val['injection_recovery']<1.15)
    meta.update(accepted=accept,why='ok' if accept else 'centroid, S/N, fit or injection')
    return meta
def main():
    q=plan()
    done=SCR/('neighbor' if EXTRA else 'fits')
    done.mkdir(exist_ok=True)
    failed=set()
    while True:
        pending=0
        for r in q.itertuples():
            p=done/(r.key+'.json')
            if p.exists() or r.key in failed:continue
            if not file_for(r).exists():pending+=1;continue
            try:
                meta=one(r)
                p.write_text(json.dumps(meta))
                print(now(),r.key,meta['why'],round(meta['wave'],3),round(meta.get('star_mJy',0),2),round(meta.get('fixed_mJy',0),3),flush=True)
            except Exception:
                import traceback
                traceback.print_exc()
                failed.add(r.key)
        if '--watch' not in sys.argv or not pending or Time.now().mjd>Time('2026-12-16T00:20:00').mjd:break
        time.sleep(60)
    if len(list(done.glob('obs*.json')))==len(q):
        d=pd.DataFrame([json.loads(p.read_text()) for p in sorted(done.glob('obs*.json'))])
        d.to_csv(ROOT/('neighbor.csv' if EXTRA else 'fits.csv'),index=False)
if __name__=='__main__':main()
