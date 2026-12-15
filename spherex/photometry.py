"""Quick-look DR1 cube photometry. Estimate positional confusion empirically."""
import numpy as np,pandas as pd,sys,json,warnings
from scipy import ndimage as ndi
from astropy.io import fits
from collect import SCR,ROOT,targets
sys.path.insert(0,str(ROOT.parent/'infrared'))
from analyze import MODELS,TEMP,DATA
OMEGA=4*np.pi/(12*(32*512)**2)
BANDS={'J':(1.19,1.32),'blue':(1.10,1.17),'water':(1.37,1.47),
       'H':(1.51,1.66),'red':(1.72,1.83),'W1':(3.2,3.8),'W2':(4.4,4.92)}
def band(w,k):
    lo,hi=BANDS[k]
    return (w>=lo)&(w<=hi)
def thermal(w):
    # Compute F_nu (microJy) per unit W2 normalization. CALSPEC F_lambda
    # is in erg cm^-2 s^-1 Angstrom^-1. Convert using c in Angstrom/s.
    v=fits.getdata(DATA/'vega.fits',1)
    lam,q=np.loadtxt(DATA/'RSR-W2.txt',usecols=(0,1)).T
    ve=np.interp(lam*1.e4,v['WAVELENGTH'],v['FLUX'])
    amp=np.trapezoid(ve*q*lam,lam)
    m=np.expm1(14387.76877/TEMP[:,None]/lam)**-1/lam**5
    scale=amp/np.trapezoid(m*q*lam,lam)
    fl=scale[:,None]/np.expm1(14387.76877/TEMP[:,None]/w)/w**5
    return fl*(w*1.e4)**2/2.99792458e18*1.e29
def predictions(r,w,model):
    e1=3*np.hypot(.03,r.e_W1)
    e2=3*np.hypot(.03,r.e_W2)
    lo=np.maximum(r.W1-e1-MODELS['W1'],r.W2-e2)
    hi=np.minimum(r.W1+e1-MODELS['W1'],r.W2+e2)
    ok=hi>=lo
    if not ok.any():return np.nan,np.nan,np.nan
    pred=model[:,band(w,'J')].mean(axis=1)
    ii=np.argmin(abs(TEMP-r.T12))
    return pred[ii]*10**(-.4*r.W2),np.max(pred[ok]*10**(-.4*lo[ok])),max(TEMP[ok])
def kernels(x,y,jac,sigma=4.5):
    # Integrate a circular trial profile over the sheared pixel parallelogram.
    yy,xx=np.mgrid[-4:5,-4:5]
    profile=np.zeros_like(xx,dtype=float)
    grid=(np.arange(9)+.5)/9-.5
    for dy in grid:
        for dx in grid:
            uv=np.stack([xx+dx-x,yy+dy-y],axis=-1)@jac
            profile+=np.exp(-.5*np.sum(uv**2,axis=-1)/sigma**2)
    profile/=profile.sum()
    rad=np.hypot(xx-x,yy-y)
    return profile,profile/(profile**2).sum(),(rad<=1.4).astype(float),(rad>=2.4)&(rad<=4)
def measure(cube,w,p,k,ap,ann):
    # Use one robust local background estimate per channel and aperture.
    ny,nx=cube.shape[1:]
    out=np.full((2,len(w),ny,nx),np.nan)
    for i,im in enumerate(cube):
        good=np.isfinite(im)
        if not good.any():continue
        clean=np.where(good,im,np.nanmedian(im))
        b=ndi.median_filter(clean,footprint=ann,mode='nearest')
        for n,kernel in enumerate([k,ap]):
            effective=kernel*(kernel>kernel.max()*1e-4)
            effective/=np.sum(effective*p) if n==0 else 1.
            flux=ndi.correlate(clean,effective,mode='nearest')-effective.sum()*b
            g=ndi.correlate(good.astype(float),effective,mode='nearest')/effective.sum()
            out[n,i]=np.where(g>=.97,flux,np.nan)
    return out
def colors(w,arr):
    b={}
    for name in BANDS:
        a=arr[band(w,name)]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            # Ignore a single extreme channel in the J window.
            b[name]=np.where(np.isfinite(a).sum(axis=0)>=int(np.ceil(len(a)*.75)),np.nanmedian(a,axis=0),np.nan)
    for middle,left,right in [('J','blue','water'),('H','water','red')]:
        l,m,h=[np.mean(w[band(w,key)]) for key in [left,middle,right]]
        b[middle+'_peak']=b[middle]-((h-m)*b[left]+(m-l)*b[right])/(h-l)
    return b
def stats(v):
    center=np.nanmedian(v)
    return center,1.4826*np.nanmedian(abs(v-center))
def photometry(r,z,model):
    cube=z['cube'].astype(float)*OMEGA*1.e12
    w=z['wave']
    x,y=float(z['x']),float(z['y'])
    xc,yc=round(x),round(y)
    ny,nx=cube.shape[1:]
    edge=min(xc,yc,nx-xc-1,ny-yc-1)
    info=dict(CWISE=r.CWISE,control=r.J_available,x=x,y=y,edge=edge)
    if edge<4:return info,None,None,None
    p,k,ap,ann=kernels(x-xc,y-yc,z['jac'])
    smooth,aper=measure(cube,w,p,k,ap,ann)
    b=colors(w,smooth);ab=colors(w,aper)
    yy,xx=np.indices((ny,nx))
    r0=np.hypot(xx-xc,yy-yc)
    blank=(r0>=6)&(xx>=4)&(yy>=4)&(xx<nx-4)&(yy<ny-4)
    blank&=np.isfinite(b['J'])&np.isfinite(b['J_peak'])&np.isfinite(b['H_peak'])
    info['n_sky']=int(blank.sum())
    if blank.sum()<100:return info,None,None,None
    skies={}
    for key in ['J','J_peak','H','H_peak','W1','W2']:
        val=b[key][yc,xc]
        v=b[key][blank]
        center,sigma=stats(v)
        info[key]=val-center
        info[key+'_sigma']=sigma
        info[key+'_z']=(val-center)/sigma
        info[key+'_rank']=(1+np.sum(v>=val))/(1+np.sum(np.isfinite(v))) if np.isfinite(val) else np.nan
        skies[key]=(v-center)/sigma
    info['ap_J']=ab['J'][yc,xc]-np.nanmedian(ab['J'][blank])
    info['ap_J_z']=info['ap_J']/stats(ab['J'][blank])[1]
    info['local_max']=bool(b['J'][yc,xc]>=np.max(b['J'][r0<=1.45]))
    info['neighbor_J']=np.nanmax(b['J'][(r0>0)&(r0<=2.25)])-np.nanmedian(b['J'][blank])
    info['nominal'],info['upper'],info['limit_K']=predictions(r,w,model)
    info['ref_Jmag']=next((v for v in [r.JUHS,r.JVHS,r.J2MASS,r.JDENIS] if np.isfinite(v)),np.nan)
    info['ref_uJy']=1594.e6*10**(-.4*info['ref_Jmag'])
    results=[]
    for i,wave in enumerate(w):
        v=smooth[i,blank]
        if np.isfinite(v).sum()<100:continue
        m,s=stats(v)
        results.append(dict(CWISE=r.CWISE,channel=i,micron=wave,flux=smooth[i,yc,xc]-m,sigma=s,
                          aperture=aper[i,yc,xc]-np.nanmedian(aper[i,blank])))
    # Inject a spectrally flat source into J channels at each blank location.
    # A local additive shift commutes with the median taken across channels.
    # The annulus contribution is negligible and monitored explicitly.
    inj=[]
    for width in [3.5,4.5,6.0]:
        prof=kernels(x-xc,y-yc,z['jac'],width)[0]
        gains=(k*prof).sum()
        sky_upper=k.sum()*prof[ann].max()
        for flux in [50,100,200,400]:
            score=skies['J']+flux*(gains-sky_upper)/info['J_sigma']
            inj.append(dict(CWISE=r.CWISE,sigma_arcsec=width,input_uJy=flux,response=gains,
                     sky_bound=sky_upper,over5=float((score>=5).mean()),blank_over5=float((skies['J']>=5).mean())))
    return info,skies,results,inj
def run(partial=False):
    cat=targets()
    out=[];nulls=[];measurements=[];injections=[];meta=[];model=None
    for r in cat.itertuples():
        p=SCR/(r.CWISE+'.npz')
        if not p.exists():
            if partial:continue
            raise FileNotFoundError(p)
        with np.load(p) as z:
            if model is None:model=thermal(z['wave']);wave=z['wave']
            assert np.allclose(z['wave'],wave)
            info,s,rec,inj=photometry(r,z,model)
        out.append(info)
        meta.append(json.loads(p.with_suffix('.json').read_text()))
        if s is None:continue
        nulls.append((r.J_available,s))
        measurements.extend(rec);injections.extend(inj)
    d=pd.DataFrame(out)
    print(d[['CWISE','control','J','J_sigma','J_z','J_rank','J_peak_z','H_peak_z','upper','local_max']].round(3).to_string(index=False),flush=True)
    if partial:return
    d.to_csv(ROOT/'photometry.csv',index=False)
    pd.DataFrame(measurements).to_csv(ROOT/'spectra.csv',index=False)
    pd.DataFrame(injections).to_csv(ROOT/'injections.csv',index=False)
    pd.DataFrame(meta).to_csv(ROOT/'manifest.csv',index=False)
    rng=np.random.default_rng(864092)
    table=[]
    for group in [False,True]:
        sub=d[(d.control==group)&(d.n_sky>=100)]
        for key in ['J','J_peak','H_peak']:
            obs=sub[key+'_z'].values
            assert np.isfinite(obs).all()
            b=np.array([rng.choice(s[key],size=49999) for g,s in nulls if g==group])
            assert len(b)==len(obs)
            # Same clipping for object and translated sky. Positive contamination
            # is common, so a zero-mean normal reference would be inappropriate.
            avg=np.clip(obs,-4,4).mean()
            null=np.clip(b,-4,4).mean(axis=0)
            p=(1+int(np.sum(null>=avg)))/50000.
            table.append(dict(control=group,key=key,n=len(obs),mean=avg,sky_mean=np.mean(null),sky95=np.quantile(null,.95),p=p))
    pd.DataFrame(table).to_csv(ROOT/'population.csv',index=False)
    print(pd.DataFrame(table).to_string(index=False))
if __name__=='__main__':run('--partial' in sys.argv)
