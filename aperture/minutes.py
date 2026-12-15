"""Test the predicted beam boundaries on a second integration time at Kepler-27."""
from pixels import *
sys.path.insert(0,str(ROOT.parent/'nodes'/'test'))
import orbit
from scipy.optimize import brentq

def timing(s,q,eid):
    d=COEFF[(COEFF.quarter==q)&(COEFF.episode==eid)&(COEFF.direct>0)]
    center=d.bkjd.mean()
    probe=center+np.arange(-720,721)/1440.
    def state(t):
        return orbit.beam(*s.positions(t[:,None]),s.ra,s.rb)
    x=state(probe)
    assert np.max(abs(s.profile(d.bkjd.values)-d.direct.values))<.001
    cut=np.flatnonzero(np.diff(x))
    cross=[]
    for i in cut:
        cross.append(brentq(lambda t:state(np.array([t]))[0]-.5,probe[i],probe[i+1],xtol=1.e-10))
    print('Boundaries',q,center,cross,flush=True)
    assert len(cross)==2 and cross[0]<center<cross[1]
    return cross

def series(q,m):
    with fits.open(path(q,m)) as f:
        d=f[1].data
        ap=(f[2].data&2)>0
        y=d['FLUX'][:,ap].astype(float).sum(axis=1)
        time=d['TIME'].astype(float)
        idx=d['CADENCENO'].astype(int)
        good=(d['QUALITY']==0)&np.isfinite(y)&np.isfinite(time)
        dt=f[1].header['TIMEDEL']
    assert np.all(np.diff(idx)==1)
    t=np.interp(idx,idx[good],time[good])
    start=np.flatnonzero(good)[0]
    end=np.flatnonzero(good)[-1]
    t[:start]=t[start]+(idx[:start]-idx[start])*dt
    t[end+1:]=t[end]+(idx[end+1:]-idx[end])*dt
    assert np.all(np.diff(t)>0)
    for p in PLAN.itertuples():
        dist=abs((t-p.koi_time0bk+.5*p.koi_period)%p.koi_period-.5*p.koi_period)
        good&=dist>p.koi_duration/24+survey.CADENCE
    return t,np.where(good,y,np.nan),idx

def average(t,y,lo,hi):
    i=np.searchsorted(t,lo)
    j=np.searchsorted(t,hi)
    total=np.r_[0,np.cumsum(np.nan_to_num(y))]
    good=np.r_[0,np.cumsum(np.isfinite(y))]
    n=good[j]-good[i]
    required=(np.asarray(hi)-lo)/np.median(np.diff(t))
    return np.where(n>=.5*required,(total[j]-total[i])/np.maximum(n,1),np.nan),n

def triplet(t,y,start,end):
    dur=end-start
    h=(t>=t[0]+dur)&(t<=t[-1]-2*dur)&(abs(t-start)>=3*dur)
    loc=np.r_[start,t[h]]
    v=[average(t,y,loc+j*dur,loc+(j+1)*dur) for j in [-1,0,1]]
    (a,b,c),cnt=zip(*v)
    valid=np.isfinite(a+b+c)
    out={}
    for i,k in enumerate(['before','inside','after']):
        out[k]=v[i][0][0]
        out[k+'_n']=cnt[i][0]
    for name,d in [('rise',b-a),('fall',b-c),('excess',b-.5*(a+c)),('minimum',np.minimum(b-a,b-c))]:
        sample=d[valid]
        out[name]=d[0]
        out[name+'_mad']=mad(sample)
        out[name+'_rank']=(sample>=d[0]-1.e-9).mean() if valid[0] else np.nan
    out['n_shifts']=int(valid.sum())
    return out

def compare(q,obs,begin,end):
    t0=obs.t
    f=obs.fields['SAP_FLUX']
    baseline=np.nanmedian(f[obs.good])
    records=[]
    window=[]
    rows=[]
    for m in [1,2,3]:
        t,y,idx=series(q,m)
        j=np.searchsorted(.5*(t0[:-1]+t0[1:]),t)
        ok=np.isfinite(y)
        n=np.bincount(j[ok],minlength=len(f))
        means=np.bincount(j[ok],weights=y[ok],minlength=len(f))/np.maximum(n,1)
        use=obs.good&(n==30)
        err=1.e6*(means[use]-f[use])/baseline
        records.append(dict(quarter=q,month=m,n=use.sum(),offset_ppm=np.median(err),scatter_ppm=mad(err),
            correlation=np.corrcoef(means[use],f[use])[0,1]))
        if not (t[0]<=begin and end<=t[-1]):continue
        middle=(t>=begin)&(t<end)
        y=1.e6*(y/np.nanmedian(y)-1.)
        duration=end-begin
        data=triplet(t,y,begin,end)
        data.update(quarter=q,month=m,start=begin,end=end,duration_min=duration*1440.)
        print(q,'short',data['before'],data['inside'],data['after'],data['minimum_rank'],flush=True)
        for k,bound in [('enter',begin),('exit',end)]:
            (lo,n1),(hi,n2)=[average(t,y,bound+i/24.,bound+(i+1)/24.) for i in [-1,0]]
            data[k+'_change']=float((hi-lo)*(1. if k=='enter' else -1.))
            data[k+'_n_before']=n1
            data[k+'_n_after']=n2
        for amp in [500.,1500.]:
            trial=triplet(t,y+amp*middle,begin,end)
            data[f'change_{int(amp)}']=trial['excess']-data['excess']
            data[f'rank_{int(amp)}']=trial['minimum_rank']
        rows.append(data)
        for item in np.flatnonzero((t>=begin-2*duration)&(t<=end+2*duration)):
            window.append(dict(quarter=q,cadence=idx[item],bkjd=t[item],ppm=y[item],predicted=middle[item]))
    return records,window,rows

def run():
    s=orbit.Trajectory(KIC,True)
    obs={q.number:q for q in survey.load(KIC,'late')}
    records=[]
    window=[]
    stats=[]
    for q,eid in LEADS:
        r,w,d=compare(q,obs[q],*timing(s,q,eid))
        assert len(d)==1
        records+=r
        window+=w
        stats+=d
    save(records,'cadence_check.csv')
    save(window,'minute_samples.csv')
    save(stats,'boundaries.csv')
if __name__=='__main__':run()
