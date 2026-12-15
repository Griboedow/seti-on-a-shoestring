"""MIPS 24 and 70 micron image photometry independent of the source model."""
import json
import warnings
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS,FITSFixedWarning
from astropy import units as u
from scipy.optimize import least_squares
from scipy.ndimage import map_coordinates, distance_transform_edt
from retrieve import ROOT,DATA,field
warnings.filterwarnings('ignore', category=FITSFixedWarning)

ID=1005873614080407296
ARCSEC=180*3600/np.pi

def propagated(d):
    # Include the 2008-epoch parallax as seen from Spitzer.
    h=fits.getheader(DATA/'SPITZER_M1_26051584_0000_0001_2_bcd.fits')
    t=Time(h['MJD_OBS'],format='mjd',scale='utc')
    xyz=np.array([h['SPTZR_'+k] for k in 'XYZ'])*u.km+get_body_barycentric('sun',t).xyz
    xyz=xyz.to_value(u.au)
    a,b=np.deg2rad(d.ra),np.deg2rad(d.dec)
    east=np.column_stack([-np.sin(a),np.cos(a),np.zeros(len(a))])
    north=np.column_stack([-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)])
    d=d.copy()
    d['ra08']=d.ra+((t.jyear-2016)*d.pmra-d.parallax*(east@xyz))/3.6e6/np.cos(b)
    d['dec08']=d.dec+((t.jyear-2016)*d.pmdec-d.parallax*(north@xyz))/3.6e6
    return d

def offset(p,q):
    return np.array([(p[0]-q[0])*np.cos(np.deg2rad(q[1])),p[1]-q[1]])*3600

def local(w,p):
    x,y=w.world_to_pixel_values(*p)
    rx,dy=w.pixel_to_world_values([x-.5,x+.5,x,x],[y,y,y-.5,y+.5])
    mat=np.array([[rx[1]-rx[0],rx[3]-rx[2]],[dy[1]-dy[0],dy[3]-dy[2]]])
    mat[0]*=np.cos(np.deg2rad(p[1]))
    return np.array([x,y]),mat*3600

def cut(a,w,p,radius):
    cen,mat=local(w,p)
    det=abs(np.linalg.det(mat))
    k=int(radius/np.sqrt(det)*1.1)+2
    x,y=np.rint(cen).astype(int)
    yl,yh=max(0,y-k),min(a.shape[0],y+k+1)
    xl,xh=max(0,x-k),min(a.shape[1],x+k+1)
    yy,xx=np.mgrid[yl:yh,xl:xh]
    vec=np.stack((xx-cen[0],yy-cen[1]),axis=0).reshape(2,-1)
    e,n=mat@vec
    return e,n,a[yl:yh,xl:xh].astype(float).ravel(),mat,det

def centroid(a,w,p):
    e,n,z,mat,det=cut(a,w,p,12)
    use=(np.hypot(e,n)<7)&np.isfinite(z)
    e,n,z=e[use],n[use],z[use]
    def fun(x):
        scale,de,dn,s,b=x
        return scale*np.exp(-((e-de)**2+(n-dn)**2)/(2*s**2))+b-z
    out=least_squares(fun,[max(.05,z.max()-np.median(z)),0,0,2.6,np.median(z)],
                      bounds=([0,-4,-4,1,-np.inf],[np.inf,4,4,4,np.inf]),loss='soft_l1',f_scale=.2)
    peak,de,dn,sigma,base=out.x
    q=(p[0]+de/3600/np.cos(np.deg2rad(p[1])),p[1]+dn/3600)
    return q,dict(east=de,north=dn,fwhm=2.355*sigma,peak=peak)

def aperture(a,w,p,radius,bg1,bg2,factor,exclude=(),sub=24):
    # Integrate fractional boundary pixels in each local WCS Jacobian.
    e,n,z,mat,area=cut(a,w,p,bg2)
    r=np.hypot(e,n)
    sky=(r>bg1)&(r<=bg2)&np.isfinite(z)
    for pos,mask_radius in exclude:
        de,dn=offset(pos,p)
        sky&=np.hypot(e-de,n-dn)>mask_radius
    b=np.nanmedian(z[sky])
    keep=r<radius+np.sqrt(area)
    q=(np.arange(sub)+.5)/sub-.5
    xx,yy=np.meshgrid(q,q)
    u,v=mat@np.stack([xx.ravel(),yy.ravel()])
    weight=(((e[keep,None]+u)**2+(n[keep,None]+v)**2)<=radius**2).mean(axis=1)
    value=z[keep]-b
    frac=weight[np.isfinite(value)].sum()*area/(np.pi*radius**2)
    # Surface brightness is already calibrated in MJy/sr.
    return dict(mJy=1e9*area/ARCSEC**2*factor*np.nansum(weight*value),sky=b,
                area_fraction=frac,sky_pixels=int(sky.sum()))

def blanks(a,h,cov,radius,bg1,bg2,factor):
    """Local noise from non-overlapping apertures in a similar coverage range."""
    w=WCS(h)
    origin,mat=local(w,TARGET)
    pix=np.sqrt(abs(np.linalg.det(mat)))
    x0,y0=np.rint(origin).astype(int)
    threshold=cov[y0,x0]*.55
    yy,xx=np.indices(a.shape)
    rows=[]
    step=int(np.ceil(2.1*radius/pix))
    for iy in range(y0%step,a.shape[0],step):
        for ix in range(x0%step,a.shape[1],step):
            if cov[iy,ix]<threshold or np.hypot(ix-x0,iy-y0)*pix<=2*radius:
                continue
            p=w.pixel_to_world_values(ix,iy)
            if np.min([np.linalg.norm(offset(t,p)) for t in FIELD])<1.6*radius:
                continue
            q=aperture(a,w,p,radius,bg1,bg2,factor,sub=12)
            if q['area_fraction']>=.98 and q['sky_pixels']>.65*np.pi*(bg2**2-bg1**2)/pix**2:
                rows.append(dict(east=offset(p,TARGET)[0],north=offset(p,TARGET)[1],
                                 mJy=q['mJy'],coverage=cov[iy,ix]))
    return rows

def test_neighbor(a,w):
    # Empirical shape from the other bright, compact MIPS24 object in the field.
    # Lines of sight at the same separation supply angular controls.
    p,_=centroid(a,w,TARGET)
    b,_=centroid(a,w,FIELD[2])
    pos,mat=local(w,b)
    e,n,z,_,_=cut(a,w,p,18)
    sel=(np.hypot(e,n)<16)&np.isfinite(z)
    e,n,z=e[sel],n[sel],z[sel]
    chip=a.astype(float)
    nearest=distance_transform_edt(~np.isfinite(chip),return_distances=False,return_indices=True)
    chip=chip[tuple(nearest)]
    def sample(x,y):
        xy=np.linalg.solve(mat,np.stack([e-x,n-y]))+pos[:,None]
        v=map_coordinates(chip,xy[::-1],order=3)
        return v-np.median(v)
    host=sample(0,0)
    displacement=offset(NEIGHBOR,TARGET)
    home,home_mat=local(w,p)
    sky=np.median(z[np.hypot(e,n)>13])
    rows=[]
    for angle in range(0,360,30):
        theta=np.deg2rad(angle)
        delta=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])@displacement
        sec=sample(*delta)
        design=np.column_stack([host,sec,np.ones(len(e)),e,n])
        fit=np.linalg.lstsq(design,z,rcond=None)[0]
        # Inject the actual target core, which differs from the field template.
        xy=np.linalg.solve(home_mat,np.stack([e-delta[0],n-delta[1]]))+home[:,None]
        add=map_coordinates(chip,xy[::-1],order=3)-sky
        add[np.hypot(e-delta[0],n-delta[1])>7]=0
        trial=np.linalg.lstsq(design,z+.25*add,rcond=None)[0]
        rows.append(dict(angle=angle,ratio=fit[1]/fit[0],rms=np.std(design@fit-z),
                         injected_ratio=trial[1]/trial[0]))
    return rows

def run():
    global TARGET,FIELD,NEIGHBOR
    g=propagated(field())
    target=g[g.source_id==ID].iloc[0]
    TARGET=(target.ra08,target.dec08)
    f=pd.read_csv(ROOT/'field.csv')
    FIELD=list(zip(f.ra,f.dec))
    other=pd.read_csv(ROOT.parent/'shortwave'/'hosts'/'allwise.csv').query('id == @ID').sort_values('offset').iloc[1]
    NEIGHBOR=other.ra,other.dec
    q24=[(7,20,32,1.61),(13,20,32,1.17),(20,20,32,1.15)]
    q70=[(16,18,39,2.04),(35,39,65,1.22)]
    ast=[]
    measures=[]
    noise=[]
    fit=[]
    for name in ['*M1*maic.fits','*.1.mosaic.fits','*.1.median_mosaic.fits',
                 '*M2*maic.fits','*M2*mfilt.fits','*M1*bcd.fits']:
        for path in sorted(DATA.glob(name)):
            a,h=fits.getdata(path,header=True)
            w=WCS(h)
            band=70 if 'M2' in path.name else 24
            native=name=='*M1*bcd.fits'
            pipeline=name.startswith('*M')
            if pipeline:
                assert h['BUNIT'].lower()=='mjy/sr'
                assert np.isclose(h['FLUXCONV'],.0447 if band==24 else 702.)
            if band==24:
                for j,point in enumerate([TARGET,*FIELD[1:3]]):
                    if j==1:
                        z=g[g.source_id==1005873579719940736].iloc[0]
                        point=z.ra08,z.dec08
                    p,out=centroid(a,w,point)
                    ast.append(dict(file=path.name,source=['target','Gaia-west','SEIP-southeast'][j],
                                    ra08=point[0],dec08=point[1],ra_fit=p[0],dec_fit=p[1],**out))
                if not native:
                    fit.extend([dict(file=path.name,**x) for x in test_neighbor(a,w)])
            for rad,inner,outer,correction in (q24 if band==24 else q70):
                masks=[(FIELD[1],8)] if band==24 else [(FIELD[2],14)]
                for use_mask in [True,False]:
                    result=aperture(a,w,TARGET,rad,inner,outer,correction,masks if use_mask else [])
                    measures.append(dict(file=path.name,band=band,exposure=h.get('EXPTIME'),radius=rad,
                        annulus_inner=inner,annulus_outer=outer,correction=correction,mask=use_mask,**result))
                if pipeline and not native and rad in [13,16]:
                    cov=fits.getdata(next(DATA.glob('*M1*mcov.fits' if band==24 else
                                              ('*M2*mfcov.fits' if 'mfilt' in name else '*M2*mcov.fits'))))
                    rows=blanks(a,h,cov,rad,inner,outer,correction)
                    noise.extend([dict(file=path.name,**x) for x in rows])
    a=pd.DataFrame(ast)
    m=pd.DataFrame(measures)
    b=pd.DataFrame(noise)
    nf=pd.DataFrame(fit)
    for obj,tag in [(a,'positions'),(m,'apertures'),(b,'blank_apertures'),(nf,'neighbor')]:
        obj.to_csv(ROOT/(tag+'.csv'),index=False,float_format='%.11g')
    print('Mosaics',m[~m.file.str.endswith('bcd.fits')].round(4).to_string(index=False))
    print(a[~a.file.str.endswith('bcd.fits')].round(5).to_string(index=False))
    print(nf[nf.angle==0].round(4).to_string(index=False))
    mask=m.file.str.endswith('_bcd.fits')&(m.exposure>2)&m['mask']&(m.radius==13)
    native=m[mask]
    out={}
    for name,d in b.groupby('file'):
        values=d.mJy
        mad=1.4826*np.median(abs(values-values.median()))
        centre=m[(m.file==name)&m['mask']&m.radius.isin([13,16])].iloc[0]
        flux=centre.mJy
        calib=.04 if centre.band==24 else .07
        scale=np.sqrt(mad**2+flux**2*(calib**2+.05**2))
        out[name]=dict(Nsky=len(values),sky_median=values.median(),sky_MAD_scale=mad,
                       sky_sd=values.std(),flux_mJy=flux,calibration=calib,aperture=.05,scale_mJy=scale)
    out['bcd']=dict(n=len(native),median=native.mJy.median(),std=native.mJy.std(),
                    mad_scale=1.4826*np.median(abs(native.mJy-native.mJy.median())),
                    group_medians=native.groupby(native.file.str.split('_').str[3]).mJy.median().to_dict())
    # Identify isolated pixels in the single frame with the largest aperture sum.
    peak=native.loc[native.mJy.idxmax()]
    z,h=fits.getdata(DATA/peak.file,header=True)
    e,n,vals,_,_=cut(z,WCS(h),TARGET,16)
    idx=(np.hypot(e,n)<13)&(vals-peak.sky>10)
    out['bcd']['largest_frame']=dict(file=peak.file,mJy=peak.mJy,above_10_MJy_sr=
            np.stack([e[idx],n[idx],vals[idx]-peak.sky],axis=1).tolist())
    (ROOT/'measurement.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    run()
