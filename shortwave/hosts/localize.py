"""Localize the component varying at the published orbital period in W3."""
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.constants import c
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from astropy import units as u
from scipy.ndimage import map_coordinates, distance_transform_edt
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

warnings.filterwarnings('ignore', category=FITSFixedWarning)
ROOT=Path(__file__).resolve().parent
ID=1005873614080407296
P=0.30992678
T0=2458357.72859
SCALE=.6875
N,E=np.mgrid[-27:28,-27:28]*SCALE

def barycentric_dates(mjd,target):
    t=Time(mjd,format='mjd',scale='utc')
    n=SkyCoord(target.ra10,target.dec10,unit='deg').cartesian.xyz
    earth=get_body_barycentric('earth',t).xyz
    correction=(np.sum(earth*n[:,None],axis=0)/c).to_value(u.day)
    return t.tdb.jd+correction

def cube(rows,target,order=3,register=False):
    images=[]
    masked=[]
    for r in rows.itertuples():
        name=f'{r.scan}{r.frame:03d}-w3-int-1b.fits.gz'
        a,h=fits.getdata(ROOT/'data'/name,header=True)
        w=WCS(h)
        offx=r.east2-rows.east2.median() if register else 0
        offy=r.north2-rows.north2.median() if register else 0
        x,y=w.world_to_pixel_values(target.ra10+(E+offx)/3600/np.cos(np.deg2rad(target.dec10)),
                                     target.dec10+(N+offy)/3600)
        invalid=~np.isfinite(a)
        if invalid.any():
            idx=distance_transform_edt(invalid,return_distances=False,return_indices=True)
            a=a[tuple(idx)]
        chip=map_coordinates(a.astype(float),[y,x],order=order)
        masked.append(int(map_coordinates(invalid.astype(float),[y,x],order=0)[np.hypot(E,N)<6].sum()))
        # A separate background per image avoids orbital leakage of the sky level.
        chip-=np.median(chip[np.hypot(E,N)>15])
        images.append(chip*10**(.4*(17.8-h['MAGZP'])))
    return np.array(images),masked

def project(images,phi):
    arg=2*np.pi*phi
    design=np.column_stack([np.ones(len(phi)),np.cos(arg),np.sin(arg)])
    layers=np.einsum('ij,jkl->ikl',np.linalg.pinv(design),images)
    mean,cos,sin=layers
    # This direction uses the fitted phase of aperture flux. No phase scan.
    core=np.hypot(E,N)<=5.5
    direction=np.arctan2(sin[core].sum(),cos[core].sum())
    aligned=cos*np.cos(direction)+sin*np.sin(direction)
    cross=-cos*np.sin(direction)+sin*np.cos(direction)
    return mean,aligned,cross,(direction/2/np.pi)%1

def corefit(a):
    use=(E**2+N**2)<8**2
    x,y,v=E[use],N[use],a[use]
    def fun(p):
        amp,e,n,s,b=p
        return amp*np.exp(-((x-e)**2+(y-n)**2)/(2*s**2))+b-v
    return least_squares(fun,[v.max(),0,0,2.6,0],
                         bounds=([0,-4,-4,1.4,-np.inf],[np.inf,4,4,5,np.inf])).x

def solve(images,phi,delta):
    avg,aligned,cross,peak=project(images,phi)
    base=corefit(avg)
    var=corefit(aligned)
    _,e,n,sig,_=base
    def profile(x,y):
        return np.exp(-((E-e-x)**2+(N-n-y)**2)/(2*sig**2))
    sel=np.hypot(E,N)<15
    design=np.stack([profile(0,0),profile(*delta),np.ones_like(E),E,N],axis=-1)[sel]
    flux=np.linalg.lstsq(design,np.stack([avg,aligned,cross],axis=-1)[sel],rcond=None)[0]
    scale=flux[0,0]
    out=dict(peak=peak,mean_east=base[1],mean_north=base[2],mean_fwhm=2.355*base[3],
             diff_east=var[1],diff_north=var[2],diff_fwhm=2.355*var[3],
             rel_east=var[1]-base[1],rel_north=var[2]-base[2],
             binary_aligned=flux[0,1]/scale,binary_cross=flux[0,2]/scale,
             neighbor_aligned=flux[1,1]/scale,neighbor_cross=flux[1,2]/scale)
    return out,(avg,aligned,cross)

def plot(layers,r,delta):
    fig,ax=plt.subplots(1,3,figsize=(11,4.35))
    fig.subplots_adjust(left=.07,right=.98,bottom=.18,top=.75,wspace=.12)
    ink='#17374b'
    fig.text(.067,.91,'Where does the periodic 12 µm signal originate?',color=ink,weight='bold',size=17)
    fig.text(.067,.835,'LHS 1817    /    13 WISE exposures in March 2010    /    7.44-hour orbital period',color=ink,size=11)
    edge=27.5*SCALE
    for i,(a,arr,title) in enumerate(zip(ax,layers,['Mean image','Orbital variation','Quarter-cycle component'])):
        vmax=np.max(layers[1]) if i else np.max(arr)
        a.imshow(arr,origin='lower',extent=(-edge,edge,-edge,edge),cmap='RdBu_r' if i else 'Blues',
                 vmin=-vmax if i else -.04*vmax,vmax=vmax)
        a.set_title(title,loc='left',size=11,color=ink,weight='bold')
        a.set(xlim=(16,-16),ylim=(-16,16),xticks=[10,0,-10],yticks=[-10,0,10])
        if i:
            a.set_yticklabels([])
        else:
            a.set_ylabel('North (arcsec)',color=ink)
        a.add_patch(Circle((r['mean_east'],r['mean_north']),4.1,fill=False,color='#ee9b00',lw=1.6))
        a.scatter(delta[0]+r['mean_east'],delta[1]+r['mean_north'],marker='x',s=58,lw=2,color='#185d43')
    fig.text(.5,.095,'East (arcsec)',ha='center',color=ink,size=10)
    fig.text(.067,.032,'Circle marks the binary core. Cross marks the southeastern neighbour. Both variation maps use the same signed scale.',size=9.6,color=ink)
    fig.savefig(ROOT/'orbital_image.png',dpi=155,facecolor='white')
    plt.close(fig)

def run():
    s=pd.read_csv(ROOT/'scores.csv').query('id == @ID').iloc[0]
    v=pd.read_csv(ROOT/'visits.csv')
    v=v[(v.name==s.designation)&(v.phase==4)&v.use].copy()
    b=pd.read_csv(ROOT/'allwise.csv').query('id == @ID').sort_values('offset')
    delta=np.array([(b.ra.iloc[1]-b.ra.iloc[0])*np.cos(np.deg2rad(s.dec10)),
                    b.dec.iloc[1]-b.dec.iloc[0]])*3600
    frames=v[['scan','frame','target_w3rchi2']].copy()
    frames['mjd']=[fits.getval(ROOT/'data'/f'{r.scan}{r.frame:03d}-w3-int-1b.fits.gz','MJD_OBS') for r in v.itertuples()]
    frames['bjd_tdb']=barycentric_dates(frames.mjd.to_numpy(),s)
    ph=((frames.bjd_tdb.to_numpy()-T0)/P)%1
    frames['phase']=ph
    results=[]
    for order,register in [(3,False),(1,False),(3,True)]:
        data,masked=cube(v,s,order,register)
        if order==3 and not register:
            frames['invalid_core_samples']=masked
            frames.to_csv(ROOT/'orbital_frames.csv',index=False,float_format='%.15g')
        for omit in ['none','masked_core',*v.scan.unique()]:
            keep=np.array(masked)==0 if omit=='masked_core' else v.scan.to_numpy()!=omit
            ans,layers=solve(data[keep],ph[keep],delta)
            results.append(dict(order=order,w2_register=register,omit=omit,n=int(keep.sum()),**ans))
            if order==3 and not register and omit=='none':
                print('Masked resampled points within 6 arcsec',masked)
                plot(layers,ans,delta)
    r=pd.DataFrame(results)
    r.to_csv(ROOT/'orbital_positions.csv',index=False,float_format='%.8g')
    print(r[r.omit.isin(['none','masked_core'])].round(4).to_string(index=False))
    a=r[(r.order==3)&(~r.w2_register)&r.omit.isin(v.scan)]
    print(a[['rel_east','rel_north','binary_aligned','neighbor_aligned']].agg(['min','max']).round(4).to_string())

if __name__=='__main__':
    run()
