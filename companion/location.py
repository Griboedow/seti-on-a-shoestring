"""Fit the location of extra W3 light after subtracting the expected photosphere."""
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates,spline_filter
from spatial import ROOT,load,visits,sky,qstar,equations,sum_eq,solve

def grid(d,offsets):
    """Return profiled template products at each offset from the moving star."""
    dx=d['xx']-d['v'][0]
    dy=d['yy']-d['v'][1]
    use=(np.hypot(dx,dy)<=5)&np.isfinite(d['img'])
    x=dx[use]
    y=dy[use]
    basis=np.linalg.qr(np.column_stack([np.ones(len(x)),x,y]))[0]
    def project(z):
        return (z-(z@basis)@basis.T)/d['noise']
    pixel=d['wcs'].all_world2pix(sky[1]+offsets/[3600*np.cos(np.radians(sky[1,1])),3600],0)-d['v']
    kernel=spline_filter(d['clean'],order=3)
    m=map_coordinates(kernel,[y+d['u'][1]-pixel[:,1,None],x+d['u'][0]-pixel[:,0,None]],
                      prefilter=False,order=3)
    T=project(m)
    base=T[0]
    data=project(d['img'][use])
    return np.column_stack([np.sum(T*T,axis=1),T@data,T@base])

def profile(products,offsets,ratio):
    norm,obs,star=products.T
    amp=np.maximum((obs-ratio*star)/norm,0)
    gain=amp**2*norm
    j=np.argmax(gain)
    return dict(east=offsets[j,0],north=offsets[j,1],amplitude=amp[j],
                loss_center=gain[j]-gain[0],loss_known=gain[j]-gain[1]),gain

def run():
    frames=[load(r,3) for r in visits().itertuples()]
    yy,xx=np.mgrid[-6:6.001:.25,-6:6.001:.25]
    east,north=(sky[2]-sky[1])*[3600*np.cos(np.radians(sky[1,1])),3600]
    offsets=np.vstack([[0,0],[east,north],np.column_stack([xx.ravel(),yy.ravel()])])
    products=np.stack([grid(d,offsets) for d in frames])
    summaries=[]
    allframes=np.arange(len(frames))
    for label,idx in [('all',allframes),('first',allframes[:5]),('last',allframes[5:]),
                      ('even',allframes[::2]),('odd',allframes[1::2])]:
        for factor in ([1.,.95,1.05,1.10] if label=='all' else [1.]):
            summary,gain=profile(products[idx].sum(axis=0),offsets,qstar*factor)
            summaries.append(dict(frames=label,photosphere_factor=factor,**summary))
            if label=='all' and factor==1:
                np.savez_compressed(ROOT/'profile.npz',xx=xx,yy=yy,loss=(gain.max()-gain[2:]).reshape(xx.shape),
                                    known=np.array([east,north]))
    result=pd.DataFrame(summaries)
    print(result.round(4).to_string(index=False))
    result.to_csv(ROOT/'profile.csv',index=False,float_format='%.8g')
    # Nearby sky grid displaced along detector axes. The templates and pixel
    # masks are otherwise identical to the true star-neighbour measurement.
    rows=[]
    for i in np.arange(-35,26,7):
        for j in np.arange(-35,36,7):
            if np.hypot(i,j)<10:
                continue
            coords=[d['v']+[i,j] for d in frames]
            if any(np.linalg.norm(p-d['u'])<10 or p[0]<6 or p[0]>d['img'].shape[1]-7 or
                   p[1]<6 or p[1]>d['img'].shape[0]-7 for p,d in zip(coords,frames)):
                continue
            eq=sum_eq([equations(d,p) for d,p in zip(frames,coords)])
            values=solve(*eq)
            rows.append(dict(dx=i,dy=j,**{k:values[k] for k in ['single','star','neighbor']}))
    field=pd.DataFrame(rows)
    field.to_csv(ROOT/'blank_sky.csv',index=False,float_format='%.8g')
    target=solve(*sum_eq([equations(d,d['v']) for d in frames]))
    for k in ['star','single']:
        level=target[k]-qstar
        print(k,'excess',level,'N',len(field),'as bright',(field[k]>=level).sum(),
              'median',field[k].median(),'scatter',1.4826*np.median(np.abs(field[k]-field[k].median())))

if __name__=='__main__':
    run()
