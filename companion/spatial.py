"""Fit the relative brightness of the two resolved stars on native WISE pixels."""
import warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from scipy.ndimage import map_coordinates,distance_transform_edt
from fetch import DATA,ROOT,TWINS,A,B,visits,name

warnings.filterwarnings('ignore',category=FITSFixedWarning)
stars=pd.read_csv(TWINS/'targets.csv').set_index('id').loc[[A,B]]
other=pd.read_csv(TWINS/'legacy.csv')
other=other[(other.id==B)&(other.ref_id!=B)].sort_values('offset').iloc[0]
sky=np.array([[s.ra10,s.dec10] for s in stars.itertuples()]+[[other.ra,other.dec]])
phot=pd.read_csv(TWINS/'allwise.csv').set_index('id').loc[[A,B]]
qcat={b:float(10**(-.4*np.diff(phot[f'W{b}mag'])[0])) for b in [2,3]}
qstar=qcat[3]*10**(-.4*stars.loc[B,'excess'])

def load(r,band):
    a,h=fits.getdata(DATA/(name(r,band)+'.gz'),header=True)
    a=a.astype(float)
    w=WCS(h)
    u,v,l=w.all_world2pix(sky,0)
    yy,xx=np.indices(a.shape)
    dist=np.hypot(xx-u[0],yy-u[1])
    ref=(dist>=8)&(dist<=11)
    blank=(dist>25)&(np.hypot(xx-v[0],yy-v[1])>15)
    bg=np.nanmedian(a[ref])
    noise=1.4826*np.nanmedian(np.abs(a[blank]-np.nanmedian(a[blank])))
    a-=bg
    fix=distance_transform_edt(~np.isfinite(a),return_distances=False,return_indices=True)
    clean=a[tuple(fix)]
    return dict(scan=r.scan_id,band=band,img=a,clean=clean,noise=noise,u=u,v=v,l=l,
                yy=yy,xx=xx,wcs=w)

def data_at(d,c,radius=5,order=3):
    dx=d['xx']-c[0]
    dy=d['yy']-c[1]
    use=(np.hypot(dx,dy)<=radius)&np.isfinite(d['img'])
    x=dx[use]
    y=dy[use]
    signal=d['img'][use]
    # Remove a separate, unconstrained inclined sky in each native exposure.
    h=np.column_stack([np.ones(len(x)),x,y])
    basis=np.linalg.qr(h)[0]
    def project(z):
        return (z-basis@(basis.T@z))/d['noise']
    def template(delta):
        q=map_coordinates(d['clean'],[y+d['u'][1]-delta[1],x+d['u'][0]-delta[0]],order=order)
        return project(q)
    return project(signal),template

def equations(d,c,radius=5,order=3):
    y,template=data_at(d,c,radius,order)
    T=np.column_stack((template((0.,0.)),template(d['l']-d['v'])))
    return T.T@T,T.T@y,y@y

def solve(C,g,y2):
    cov=np.linalg.inv(C)
    q=cov@g
    single=g[0]/C[0,0]
    # Flux needed in the neighbour to explain the entire apparent extra
    # signal in a one-source matched-filter measurement at the star.
    coupling=C[0,1]/C[0,0]
    required=(single-qstar)/coupling
    held=(g[1]-qstar*C[0,1])/C[1,1]
    return dict(single=single,star=q[0],neighbor=q[1],err_star=np.sqrt(cov[0,0]),
                err_neighbor=np.sqrt(cov[1,1]),coupling=coupling,required=required,
                neighbor_at_fixed_star=held,chi_joint=y2-q@g,
                gain_neighbor=q[1]**2/cov[1,1],gain_star=(q[0]-qstar)**2/cov[0,0])

def band_result(C,g,y2,band):
    row=solve(C,g,y2)
    if band!=3:
        for col in ['required','neighbor_at_fixed_star','gain_star']:
            row[col]=np.nan
    return row

def sum_eq(rows):
    return tuple(np.sum(v,axis=0) for v in zip(*rows))

def run():
    summaries=[]
    individual=[]
    empty=[]
    for band in [2,3]:
        frames=[load(r,band) for r in visits().itertuples()]
        for radius,order in [(4,3),(5,3),(6,3),(5,1),(5,5)]:
            normal=[equations(d,d['v'],radius,order) for d in frames]
            row=band_result(*sum_eq(normal),band)
            summary=dict(band=band,radius=radius,order=order,catalogue_ratio=qcat[band],**row)
            if radius==5 and order==3:
                # Sample the original visits with replacement. This only tests
                # repeatability over the existing scan directions.
                rng=np.random.default_rng(5764)
                marks=rng.integers(0,len(normal),size=(10000,len(normal)))
                C,g,_=[np.asarray(z)[marks].sum(axis=1) for z in zip(*normal)]
                coef=np.linalg.solve(C,g[:,:,None])[:,:,0]
                for j,k in enumerate(['star','neighbor']):
                    summary[k+'_boot_low'],summary[k+'_boot_high']=np.quantile(coef[:,j],[.025,.975])
                for d,z in zip(frames,normal):
                    individual.append(dict(scan=d['scan'],band=band,noise=d['noise'],**band_result(*z,band)))
                # Null locations at the same distance from the bright primary,
                # including the diametrically opposite detector direction.
                for theta in np.arange(30,331,15):
                    a=np.deg2rad(theta)
                    m=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
                    controls=[equations(d,d['u']+m@(d['v']-d['u'])) for d in frames]
                    results=solve(*sum_eq(controls))
                    empty.append(dict(band=band,angle=theta,**{k:results[k] for k in ['single','star','neighbor']}))
            summaries.append(summary)
    for name_,rows in [('spatial_fit',summaries),('individual',individual),('ring',empty)]:
        pd.DataFrame(rows).to_csv(ROOT/f'{name_}.csv',index=False,float_format='%.8g')
    print('Catalogue W2, W3 ratios',qcat,'photospheric W3',qstar)
    print(pd.DataFrame(summaries).round(5).to_string(index=False))
    print(pd.DataFrame(empty).groupby('band').star.describe())

if __name__=='__main__':
    run()
