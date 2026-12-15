"""Measure ON ridges and predict fixed OFF tracks in the Ma et al. data."""
from read_archive import *
from scipy.interpolate import CubicHermiteSpline
from scipy.ndimage import correlate1d
RATES=[(1.11,.25),(-.44,.07),(-.05,.10),(-.11,.03),(-.11,.02),(-.18,.04),(.10,.02),(-.126,.010)]
W=4096
def normalize(x):
    y=x.astype(float)
    y-=np.median(y,axis=-1,keepdims=True)
    y/=np.median(abs(y),axis=-1,keepdims=True)*1.4826
    return y
def score(x):
    m=np.median(x);return (x-m)/(1.4826*np.median(abs(x-m)))
def scale(slope,tsamp,hz):
    return np.sqrt(.85**2+(slope*tsamp/hz)**2/12.)
def projection(power,c,sigma):
    """Match the 16 time rows to a track plus every possible integer shift."""
    sigma=np.broadcast_to(sigma,(16,))
    col=np.rint(c).astype(int)
    width=int(np.ceil(4*np.max(sigma)))
    k=np.arange(-width,width+1)
    weights=np.exp(-.5*((k[None,:]-(c-col)[:,None])/sigma[:,None])**2)
    weights/=np.linalg.norm(weights,axis=1)[:,None]
    shifts=np.arange(width-min(col),W-width-max(col))
    out=[correlate1d(row,w,mode='constant')[ix+shifts] for row,w,ix in zip(power,weights,col)]
    return shifts,np.array(out),weights
def estimate(z,dt,hz,rate,error):
    base=(np.arange(16)-7.5)*dt
    radius=max(3*error,.05)
    grid=np.linspace(rate-radius,rate+radius,1+int(np.ceil(2*radius/.008)))
    best=-np.inf
    for slope in grid:
        s=scale(slope,dt,hz)
        shifts,q,_=projection(z,base*slope/hz,s)
        a=score(q.sum(0));i=a.argmax()
        if a[i]>best:
            best=a[i];channel=shifts[i];v=slope
    # Subchannel/velocity refinement around the winning pixel.
    sub=(np.arange(16)-7.5)*dt
    from scipy.optimize import minimize
    band=np.arange(W)
    loc=channel+sub*v/hz
    k=np.rint(loc).astype(int)[:,None]+np.arange(-20,21)
    k=k.clip(0,W-1)
    samples=np.take_along_axis(z,k,axis=1)
    def cost(p):
        c=channel+p[0]+sub*(v+p[1]*.01)/hz
        m=np.exp(-.5*((k-c[:,None])/scale(v+p[1]*.01,dt,hz))**2)
        return -np.sum((m/np.linalg.norm(m,axis=1)[:,None])*samples)
    fit=minimize(cost,[0.,0.],bounds=[(-1.,1.),(max(-1.,(rate-radius-v)*100),min(1.,(rate+radius-v)*100))])
    c=channel+fit.x[0];b=v+fit.x[1]*.01
    return dict(bin=c,offset=(c-2047)*hz,slope=b,score=best,grid_rate=v,
                limit=bool(abs(abs(rate-b)-radius)<.001))
def line(a,b,t,mode):
    if mode=='hermite':
        s=CubicHermiteSpline([a.mid,b.mid],[a.bin,b.bin],np.array([a.slope,b.slope])/a.hz)
        return s(t),s(t,1)*a.hz
    v=(b.bin-a.bin)/(b.mid-a.mid)
    return a.bin+(t-a.mid)*v,np.full(len(t),v*a.hz)
def times(r):return r.start_seconds+(np.arange(16)+.5)*r.tsamp
def target(sign):
    frames,d=read()
    m=pd.read_csv(ROOT.parent/'network'/'scans.csv')
    dt=(m.mjd.values[None,:]-d.tstart.values[:,None])*86400
    j=abs(dt).argmin(axis=1)
    assert np.all(abs(dt[np.arange(len(j)),j])<1) and np.all(m.name.iloc[j].values==d.source.values)
    d['other_scan']=j;d['time_delta_s']=dt[np.arange(len(j)),j]
    d.to_csv(ROOT/'crosscheck.csv',index=False)
    on=[]
    for ix,(name,g) in enumerate(d.groupby('candidate')):
        for r in g.iloc[::2].itertuples():
            z=np.clip(normalize(frames[name][r.scan]),-4,9)
            rate,error=RATES[ix]
            fit=estimate(z,r.tsamp,r.channel_hz,sign*rate,error)
            on.append(dict(candidate=name,source=r.source,scan=r.scan,mid=times(r).mean(),hz=r.channel_hz,
                      dt=r.tsamp,center_MHz=r.mid_MHz,**fit))
    p=pd.DataFrame(on)
    p.to_csv(ROOT/('tracks.csv' if sign==-1 else 'first_pass.csv'),index=False)
    print(p[['candidate','scan','offset','slope','score','limit']].round(3).to_string(index=False))
def trial(q,r,a,b,mode):
    c,s=line(a,b,times(r),mode)
    sig=scale(s,r.tsamp,r.channel_hz)
    shifts,v,weights=projection(q,c,sig)
    values=v.sum(0)
    if 0 not in shifts:return dict(status='outside'),None
    j=np.where(shifts==0)[0][0]
    out=dict(status='tested',offset=(c.mean()-2047)*r.channel_hz,rate=np.mean(s),score=score(values)[j],
        n=len(shifts),higher=int(np.sum(values>=values[j])),rank=float(np.mean(values>=values[j])),
        positive_rows=int(np.sum(v[:,j]>0)),unit_response=1./weights.max(axis=1).mean(),
        core_peak=np.median(np.max(weights,axis=1)))
    return out,pd.Series(values,index=shifts)
def predict(sign):
    frames,d=read()
    suffix='' if sign==-1 else '_first'
    tr=pd.read_csv(ROOT/('tracks.csv' if sign==-1 else 'first_pass.csv'))
    out=[];summary=[];injections=[]
    for name,g in d.groupby('candidate'):
        t=tr[tr.candidate==name].reset_index(drop=True)
        a,m,b=t.iloc[0],t.iloc[1],t.iloc[2]
        for mode in ['linear','hermite']:
            points=[]
            for scan,i,j in [(2,0,2),(1,0,1),(3,1,2),(5,1,2)]:
                if mode=='hermite' and scan==5:continue
                r=g.iloc[scan]
                z=np.clip(normalize(frames[name][scan]),-4,9)
                result,v=trial(z,r,t.iloc[i],t.iloc[j],mode)
                out.append(dict(candidate=name,scan=scan,source=r.source,mode=mode,**result))
                if scan in (1,3) and v is not None:points.append(v)
            pred,rate=line(a,b,np.array([m.mid]),mode)
            rec=dict(candidate=name,mode=mode,mid_error_hz=(m.bin-pred[0])*m.hz,
                mid_rate_error=m.slope-rate[0],on_first_to_last=(b.offset-a.offset)/(b.mid-a.mid),
                largest_slope_difference=max(abs(t.slope-(b.offset-a.offset)/(b.mid-a.mid))))
            if len(points)==2:
                joint=(points[0]+points[1]).dropna()
                shift=joint.index.to_numpy()
                delta=joint.to_numpy()
                rank=np.mean(delta>=joint[0])
                rec.update(n=len(joint),higher=int(np.sum(delta>=joint[0])),rank=rank,
                    adjusted=min(16*rank,1.),z=score(delta)[shift==0][0])
                if mode=='linear':
                    # Inject into raw normalized real rows at 128 fixed translations.
                    tests=np.unique(np.rint(np.linspace(min(shift)+25,max(shift)-25,128)).astype(int))
                    for amp in [.25,.5,1.,2.]:
                        stats=[]
                        for scan,i,j in [(1,0,1),(3,1,2)]:
                            r=g.iloc[scan];z=normalize(frames[name][scan])
                            c,s=line(t.iloc[i],t.iloc[j],times(r),mode)
                            sig=scale(s,r.tsamp,r.channel_hz)
                            u,w,weights=projection(np.clip(z,-4,9),c,sig)
                            stride=np.arange(weights.shape[1])-weights.shape[1]//2
                            idx=np.rint(c).astype(int)[None,:,None]+tests[:,None,None]+stride
                            orig=z[np.arange(16)[None,:,None],idx]
                            data=orig+amp*weights[None,:,:]/weights.max(axis=1)[None,:,None]
                            stats.append(np.sum(weights[None,:,:]*np.clip(data,-4,9),axis=(1,2)))
                        # Threshold from the unmodified, translated controls.
                        p=np.mean(delta[:,None]>=(stats[0]+stats[1])[None,:],axis=0)
                        injections.append(dict(candidate=name,peak_mad=amp,n=len(p),recovered=int(np.sum(16*p<=.05))))
            summary.append(rec)
    pd.DataFrame(out).to_csv(ROOT/f'predicted{suffix}.csv',index=False)
    pd.DataFrame(injections).to_csv(ROOT/f'injections{suffix}.csv',index=False)
    s=pd.DataFrame(summary)
    s.to_csv(ROOT/f'validation{suffix}.csv',index=False)
    print(s[s['mode']=='linear'].round(4).to_string(index=False))
if __name__=='__main__':
    import sys
    sign=1 if '--first' in sys.argv else -1
    if '--predict' in sys.argv:predict(sign)
    else:target(sign)
