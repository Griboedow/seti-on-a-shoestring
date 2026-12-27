"""Measure registered C3 aperture sums plus the local blank and stellar tracks."""
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.constants import c
from astropy.time import Time, TimeDelta
from timecheck import trajectory, correction, C, N
import astropy.units as u
from astropy.io import fits
from scipy.ndimage import map_coordinates
from register import HERE,SCR,TARGET

RADII=[1.5,2.5,3.5]
BASE=HERE.parents[1]


def times():
    d=pd.read_csv(HERE/'frames.csv').merge(pd.read_csv(HERE/'astrometry.csv')
        [['name','x','y','radius','valid','med_held']],on='name',validate='one_to_one')
    t=Time(d.mjd.to_numpy(),format='mjd',scale='utc')
    direction=SkyCoord(234.275578,-19.142935,unit='deg').cartesian.xyz.value
    earth=get_body_barycentric('earth',t).xyz.to_value(u.au)
    d['bkjd']=t.tdb.jd-2454833+(direction@earth)/c.to_value(u.au/u.day)
    epoch,model,clocks=trajectory()
    d['clock_s']=correction(d,clocks)[0]
    corrected=t-TimeDelta(d.clock_s.to_numpy(),format='sec')
    origin=Time(2454833.,format='jd',scale='tdb')
    position=model((corrected.tdb-Time(epoch,format='jd',scale='tdb')).sec)
    d['soho_bkjd']=(corrected.tdb-origin).jd+position@N/C/86400
    ev=pd.read_csv(BASE/'smear/events.csv')
    dt=(d.bkjd.to_numpy()[:,None]-ev.bkjd.to_numpy())*1440
    edge=np.abs(dt)-ev.duration_hours.to_numpy()*30
    d['edge_min']=edge.min(axis=1)
    d['event']=np.where(d.edge_min<=0,edge.argmin(axis=1)+1,0)
    actual=(d.soho_bkjd.to_numpy()[:,None]-ev.bkjd.to_numpy())*1440
    corrected_edge=np.abs(actual)-ev.duration_hours.to_numpy()*30
    d['soho_edge_min']=corrected_edge.min(axis=1)
    np.testing.assert_array_equal(edge<=0,corrected_edge<=0)
    return d


def tracks(d,stars,paths):
    # Six-pixel grid. Exclude offsets near the central occulter at any time.
    dy,dx=np.mgrid[-60:61:6,-60:61:6]
    r=np.hypot(dx,dy)
    delta=np.c_[dx.ravel(),dy.ravel()][((r>=12)&(r<=60)).ravel()]
    ctr=d[['x','y']].to_numpy()
    pos=ctr[:,None,:]+delta[None,:,:]
    mask=np.linalg.norm(pos-[518,532],axis=-1).min(axis=0)>105
    # Positive controls are nearby catalog stars tracked in the same way.
    i=stars.index[stars.source_id==TARGET].item()
    dist=np.linalg.norm(paths-paths[:,i:i+1,:],axis=2).mean(axis=0)
    keep=np.flatnonzero((dist>12)&(dist<95)&(stars.phot_g_mean_mag<9.5)&
                           (np.linalg.norm(paths-[518,532],axis=2).min(axis=0)>105))
    idx=np.r_[i,keep]
    offsets=np.vstack([np.zeros((1,2)),delta[mask],(paths[:,keep]-ctr[:,None,:]).mean(axis=0)])
    info=pd.DataFrame(offsets,columns=['dx','dy'])
    info['track']=np.arange(len(info))
    info['kind']=['target']+['offset']*mask.sum()+['star']*len(keep)
    info.loc[info.kind!='offset','G']=stars.phot_g_mean_mag.to_numpy()[idx]
    info.loc[info.kind!='offset','source_id']=stars.source_id.to_numpy()[idx].astype(str)
    return info,np.concatenate([ctr[:,None,:],pos[:,mask],paths[:,keep,:]],axis=1)


def measure(img,pos):
    # Bilinear subpixel sampling on a grid centered on the moving source.
    v,u=np.mgrid[-7:8,-7:8]
    r=np.hypot(v,u)
    y=pos[:,1,None,None]+v
    x=pos[:,0,None,None]+u
    z=map_coordinates(img,[y,x],order=1,mode='constant',cval=np.nan)
    bg=np.median(z[:,(r>=4)&(r<=7)],axis=1)
    flux=np.array([(z[:,r<=a]-bg[:,None]).sum(axis=1) for a in RADII])
    return flux,z[0]-bg[0]


def main():
    d=times()
    stars=pd.read_csv(HERE/'stars.csv.gz')
    paths=np.load(SCR/'positions.npy')
    print(pd.crosstab(d.event,d.valid))
    # Discard any frame with missing raw values around the target.
    def clean(r):
        x,y=int(r.x),int(r.y)
        return bool(np.all(fits.getdata(SCR/r.name)[y-9:y+10,x-9:x+10]>0))
    d['complete']=[clean(r) for r in d.itertuples()]
    d['use']=d.valid & d.complete
    d.to_csv(HERE/'timeline.csv',index=False,float_format='%.13g')
    good=d[d.use].copy()
    meta,pos=tracks(good,stars,paths[d.use])
    meta.to_csv(HERE/'tracks.csv',index=False,float_format='%.11g')
    print(meta.kind.value_counts(),flush=True)
    imgs,all_flux=[],[]
    for _,g in good.groupby('block'):
        # The target moves by many pixels across each of the two sequences.
        cube=[]
        for rec in g.itertuples():
            raw,h=fits.getdata(SCR/rec.name,header=True)
            a=raw[405:640,550:966].astype(float)
            a[a<=0]=np.nan
            cube.append((a-h['OFFSET'])/rec.seconds)
        cube=np.stack(cube)
        cube-=np.nanmedian(cube,axis=0)
        for img in cube:
            flux,z=measure(img,pos[len(imgs)]-[550,405])
            assert np.all(np.isfinite(flux[:,0]))
            imgs.append(z)
            all_flux.append(flux)
    flux=np.stack(all_flux)
    columns=['name','track','r15','r25','r35']
    out=pd.DataFrame(flux.transpose(0,2,1).reshape(-1,3),columns=columns[2:])
    out['track']=np.tile(meta.track,len(good))
    out['name']=np.repeat(good.name.to_numpy(),len(meta))
    out[columns].to_csv(HERE/'apertures.csv.gz',index=False,float_format='%.8g',
                       compression={'method':'gzip','mtime':0})
    stacks=np.stack([np.median(np.stack(imgs)[(good.block==b)&(good.event==0)],axis=0) for b in [0,1]])
    pd.DataFrame(stacks.reshape(-1,15)).to_csv(HERE/'stacks.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    main()
