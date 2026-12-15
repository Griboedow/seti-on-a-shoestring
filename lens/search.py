"""Search translated and unshifted solar gravitational focal tracks in W2."""
from download import ROOT,SCR,file_for
import numpy as np,pandas as pd,sys,time,json
from scipy.spatial import cKDTree
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
A=180*3600/np.pi
C=173.14463267424 # AU/day
MAS=1000*A
GRID=A/np.linspace(A/5000,A/550,336)
# A full run searches the two tracks in the same 999 translated coordinate systems.
K=999
def vectors(t):
    a,d=np.deg2rad(t.ra0),np.deg2rad(t.dec0)
    east=np.array([-np.sin(a),np.cos(a),0])
    north=np.array([-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)])
    star=np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    motion=(t.pmra*east+t.pmdec*north)/MAS
    return star,motion,np.stack([-east,north,-star])
def paths(t,obs,days=None,grid=GRID):
    # For reception a ray crossed the Sun roughly 2z/c before detection at Earth.
    # For transmission it reaches the Sun about now and the star one stellar
    # light time later, while catalog coordinates describe retarded positions.
    times=Time(obs.mjd.values+(0 if days is None else days),format='mjd',scale='utc')
    earth=get_body_barycentric('earth',times).xyz.to_value('au').T
    sun=get_body_barycentric('sun',times)
    # Interpolate Sun position over the maximum 58-day light path from
    # five knots. The displacement is much smaller than the match radius.
    dz=2*grid/C
    a=np.linspace(0,2*max(grid)/C,5)
    from astropy import units as u
    s=get_body_barycentric('sun',times[:,None]-a[None,:]*u.day).xyz.to_value('au')
    from scipy.interpolate import CubicSpline
    ret=CubicSpline(a,s,axis=2)(dz).transpose(1,2,0)
    star,motion,basis=vectors(t)
    age=times.tdb.jyear-t.epoch
    lt=(MAS/t.plx)/C/365.25
    out=[]
    for years,origin in [(age[:,None]-dz/365.25,ret),
                         (np.broadcast_to(age[:,None]+2*lt,(len(age),len(grid))),sun.xyz.to_value('au').T[:,None,:])]:
        v=star+years[:,:,None]*motion
        v/=np.linalg.norm(v,axis=-1,keepdims=True)
        rel=origin-earth[:,None,:]-v*grid[None,:,None]
        tangent=rel@basis.T
        out.append(tangent[:,:,:2]*A/tangent[:,:,2:3])
    return np.stack(out,axis=1) # observation, receive/transmit, distance, xy
def mask_groups(obs):
    groups=[]
    for side in [0,1]:
        ids=np.flatnonzero(obs.forward.values==side)
        half=len(ids)//2
        groups.extend([ids[:half],ids[half:]])
    assert min(len(g) for g in groups)>=3
    return [groups[i] for i in [0,2,1,3]]
def select(p):
    with np.load(p) as z:
        ok=(z['dflux']>0)&(z['flux']>=5*z['dflux'])&(z['qf']>=.85)&(z['fracflux']>=.5)&(z['nm']>=3)
        f=pd.DataFrame({key:z[key][ok] for key in z.files})
        return f
def shifts(i,k):
    rng=np.random.default_rng(116188+i)
    az=rng.uniform(-np.pi,np.pi,k)
    r=np.sqrt(rng.uniform(40**2,240**2,k))
    return np.vstack([[0.,0.],np.stack([r*np.cos(az),r*np.sin(az)],axis=-1)])
def evaluate(xy,obs,data,shift):
    # One transform per field/trial for all visits, distances and axes.
    groups=mask_groups(obs)
    n=len(shift)
    hits=np.zeros((4,n,2,xy.shape[2]),dtype='u1')
    near=np.zeros((n,2,xy.shape[2]),dtype='f4')
    srcs=[]
    for b,g in enumerate(groups):
        for i in g:
            f=data[i];tr=cKDTree(f[['x','y']].to_numpy())
            for start in range(0,n,100):
                step=shift[start:start+100]
                pt=xy[i]+step[:,None,None,:]
                d,ix=tr.query(pt,distance_upper_bound=5.0000001)
                ok=d<=5.
                hits[b,start:start+len(step)]+=ok
                if b<2:near[start:start+len(step)]+=np.where(ok,5.-d,0.)
            srcs.append(len(f))
    part=hits/np.array([len(g) for g in groups])[:,None,None,None]
    # The first term wins unless the two discoveries tie. The remaining
    # terms break ties by count, then proximity. A perfect tie goes to the
    # first (largest) grid distance, independent of validation data.
    k=np.argmax(np.minimum(part[0],part[1])*10000+hits[:2].sum(axis=0)+near/1000.,axis=-1)
    chosen=np.take_along_axis(hits,k[None,:,:,None],axis=-1)[:,:,:,0]
    scores=chosen/np.array([len(g) for g in groups])[:,None,None]
    return k,chosen,scores,np.min(scores,axis=0)
def records(t,obs,data,track,axis,pick):
    xy=track[:,axis,pick]
    groups=mask_groups(obs)
    out=[]
    for i,r in enumerate(obs.itertuples()):
        f=data[i]
        p=xy[i]
        dist=np.hypot(f.x-p[0],f.y-p[1])
        j=dist.idxmin() if len(f) else -1
        g=next(b for b,x in enumerate(groups) if i in x)
        row=dict(field=t.field,name=t.name,axis=axis,au=GRID[pick],epoch=r.epoch,mjd=r.mjd,forward=r.forward,
                 split='early' if g<2 else 'late',xp=p[0],yp=p[1],n=len(f))
        if j>=0:
            s=f.loc[j]
            row.update(dict(matched=bool(dist[j]<=5),distance=dist[j],snr=s.flux/s.dflux,
                            ra=s.ra,dec=s.dec,flux=s.flux,dflux=s.dflux,x=s.x,y=s.y,nm=s.nm,flags=s.flags_unwise,info=s.flags_info,catalog_row=int(s.row)))
            # Count other dates with a source near the measured location,
            # even when the predicted track is well away from this location.
            static=0;usable=0
            for z,c in enumerate(data):
                if z==i or np.hypot(xy[z,0]-s.x,xy[z,1]-s.y)<12.:continue
                usable+=1
                static+=int((np.hypot(c.x-s.x,c.y-s.y)<=3).any())
            row.update(static=static,elsewhere=usable)
        else:row['matched']=False
        out.append(row)
    return out
def one(t,obs,k=K):
    data=[select(file_for(r)) for r in obs.itertuples()]
    xy=paths(t,obs)
    sh=shifts(t.field,k)
    assert np.max(np.linalg.norm(xy,axis=-1))+240+5<t.radius
    pick,hits,frac,score=evaluate(xy,obs,data,sh)
    out=[];details=[]
    for ax in [0,1]:
        j=pick[0,ax]
        rec=records(t,obs,data,xy,ax,j)
        details.extend(rec)
        static=sum(int(v['matched'] and v.get('static',0)>=3) for v in rec)
        out.append(dict(field=t.field,name=t.name,axis=ax,au=GRID[j],n=len(obs),
                  early0=hits[0,0,ax],early1=hits[1,0,ax],late0=hits[2,0,ax],late1=hits[3,0,ax],
                  early=min(frac[:2,0,ax]),late=min(frac[2:,0,ax]),score=score[0,ax],n_match=sum(v['matched'] for v in rec),n_static=static,
                  p_field=(1+np.sum(score[1:,ax]>=score[0,ax]))/(k+1)))
    return out,details,score
def main():
    cat=pd.read_csv(ROOT/'targets.csv')
    epochs=pd.read_csv(ROOT/'epochs.csv')
    for t in cat.itertuples():
        p=SCR/f'field{t.field:02d}.npz'
        if p.exists() and '--redo' not in sys.argv:continue
        obs=epochs[epochs.field==t.field].copy().reset_index(drop=True)
        if not all(file_for(r).exists() for r in obs.itertuples()):
            if '--wait' not in sys.argv:continue
            while not all(file_for(r).exists() for r in obs.itertuples()):
                if (Time.now().mjd>Time('2026-12-16T00:26:00').mjd):return
                time.sleep(120)
        out,detail,score=one(t,obs)
        pd.DataFrame(out).to_csv(p.with_suffix('.csv'),index=False)
        pd.DataFrame(detail).to_csv(SCR/f'positions{t.field:02d}.csv',index=False)
        np.savez(p,score=score)
        print('Finished',t.field,t.name,len(obs),flush=True)
    ready=sorted(SCR.glob('field??.npz'))
    if len(ready)!=len(cat):
        print('Complete',len(ready),'of',len(cat))
        return
    null=np.stack([np.load(p)['score'] for p in ready])
    df=pd.concat([pd.read_csv(p.with_suffix('.csv')) for p in ready])
    pos=pd.concat([pd.read_csv(p) for p in sorted(SCR.glob('positions??.csv'))])
    sample=null.max(axis=(0,2))
    df['p_global']=[np.mean(sample>=x-1.e-9) for x in df.score]
    df.to_csv(ROOT/'tracks.csv',index=False)
    pos.to_csv(ROOT/'positions.csv',index=False)
    pd.DataFrame({'trial':np.arange(K+1),'best':sample,'sum':null.sum(axis=(0,2))}).to_csv(ROOT/'controls.csv',index=False)
    print(df.nlargest(5,'score').to_string(index=False))
    print('Global max p',np.mean(sample>=sample[0]-1.e-10),'sum p',np.mean(null.sum(axis=(0,2))>=null[:,0,:].sum()-1.e-10))
if __name__=='__main__':main()
