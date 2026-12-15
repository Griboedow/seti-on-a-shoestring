"""One through eight integration transients with matched translated trials."""
from confirm import *
DUR=[1,2,4,8]
HEIGHT=[0,1,3,10,30]

def scores(y):
    # y[time, trial, frequency step]
    c=np.concatenate([np.zeros_like(y[:1]),np.cumsum(y,axis=0)])
    test=[]
    ids=[]
    for n in DUR:
        b=(c[n:]-c[:-n]).transpose(1,0,2).reshape(y.shape[1],-1)
        test.append(b.max(axis=1))
        ids.append(b.argmax(axis=1))
    return np.array(test),np.array(ids)

def combined(m):
    q=rankdata(-m,axis=1,method='max')
    return rankdata(q.min(axis=0),method='max')/m.shape[1],q

def replacement(original,q,updated):
    # Replacing one translated location at a time changes the ranks of other
    # placements by no more than one. Preserve all exact ties.
    before=original[:,SELECTED]
    a=q[:,:,None]+(updated[:,None,:]>=original[:,:,None]).astype(int)
    a-=(before[:,None,:]>=original[:,:,None]).astype(int)
    new=1+(original[:,:,None]>=updated[:,None,:]).sum(axis=1)-(before>=updated)
    a[:,SELECTED,np.arange(len(SELECTED))]=new
    return (a.min(axis=0)<=new.min(axis=0)[None,:]).mean(axis=0)

def single(r):
    with np.load(SCR/f'{r.star}_{r.date}_{r.field}.npz') as u:
        x=robust(u['p'])
        f=u['f']
        dt=float(u['tsamp'])
        t=(float(u['tstart'])-r.reference_time)*86400+(np.arange(16)+.5)*dt
    step=(f[-1]-f[0])/(len(f)-1)
    width=np.hypot(1.,dt*r.rate/step/np.sqrt(12))
    frac=(r.reference_hz+t*r.rate-f[0])/step
    j=np.rint(frac).astype(int)[:,None,None]+PLACEMENTS[None,:,None]+TEST
    assert j.min()>11 and j.max()<x.shape[1]-12
    sample=np.arange(16)[:,None,None]
    channel=(np.arange(-1,2)[None,None,None,:]+j[:,:1,:,None]-frac[:,None,None,None])/width
    response=np.zeros_like(channel[:,:,:,0])
    y=np.zeros_like(j,dtype=float)
    for lag,w in [(0,1),(-10,-.5),(10,-.5)]:
        response+=w*np.exp(-.5*(channel+lag/width)**2).sum(axis=3)
        for k in range(-1,2):
            y+=w*x[sample,j+lag+k]
    m,loc=scores(y)
    p,q=combined(m)
    best=int(np.argmin(q[:,0]))
    t0,k=divmod(loc[best,0],len(TEST))
    detail=dict(duration=DUR[best],start=t0,step=int(TEST[k]),rank=p[0],value=m[best,0],
                **{f'rank_{n}':q[i,0]/len(p) for i,n in enumerate(DUR)})
    return dict(p=p,q=q,m=m,detail=detail,rows=y[:,SELECTED,:],response=response)

def simulate(r,d,v,seed):
    # Use the steady search itself to form the unclipped and re-clipped kernels.
    # Its injection table is only evaluated for date='late', field=0.
    import confirm
    saved=confirm.LEVELS
    try:
        confirm.LEVELS=HEIGHT
        full=power(r)
    finally:
        confirm.LEVELS=saved
    rng=np.random.default_rng(seed)
    peaks=pd.read_csv(SCR/f'{r.star}_late_controls.csv')
    on=full['score'].max(axis=1)
    c=np.maximum(peaks.off1.to_numpy(),peaks.off2.to_numpy())
    sv=np.minimum(rank(peaks.off1.to_numpy()),rank(peaks.off2.to_numpy()))<=.01
    def steady(old,new):
        return (np.searchsorted(np.sort(-old),-new,side='right')+1-(old[SELECTED]>=new))/len(old)
    tests=[]
    for n in DUR:
        starts=rng.integers(0,17-n,size=len(SELECTED))
        active=(np.arange(16)[:,None]-starts[None,:])%16<n
        assert np.all(active.sum(axis=0)==n)
        for k,h in enumerate(HEIGHT):
            y=d['rows']+h*d['response']*active[:,:,None]
            m,_=scores(y)
            p=replacement(d['m'],d['q'],m)
            if not k:assert np.allclose(p,d['p'][SELECTED])
            for ib in (0,79,127):
                copy=d['m'].copy()
                copy[:,SELECTED[ib]]=m[:,ib]
                assert p[ib]==combined(copy)[0][SELECTED[ib]]
            found=(p<=CUT)&~v[SELECTED]
            sy=np.where(active.T[:,None,:],full['injection'][k],full['injection'][0])
            z=(sy.sum(axis=2)-full['location'])/full['scale']
            w=z.argmax(axis=1)
            ypeak=z.max(axis=1)
            plus=(sy[np.arange(len(w)),w,:]>0).sum(axis=1)
            ok=(steady(on,ypeak)<=CUT)&(steady(on-c,ypeak-c[SELECTED])<=CUT)&(3*plus>=32)&~sv[SELECTED]
            if not k:assert np.array_equal(ok,peaks.passes.to_numpy()[SELECTED])
            tests.append(dict(star=r.star,duration=n,height=h,n=len(p),burst=found.sum(),steady=ok.sum(),both=(ok&found).sum()))
    return tests

def main():
    a=pd.read_csv(ROOT/'archive.csv')
    records=[]
    tests=[]
    for (star,label),v in a.groupby(['star','date'],sort=False):
        fields=list(v.sort_values('field').itertuples())
        d,f,g=[single(r) for r in fields]
        veto=np.minimum(f['p'],g['p'])<=.01
        ok=(d['p']<=CUT)&~veto
        records.append(dict(star=star,date=label,**d['detail'],off1=f['p'][0],off2=g['p'][0],
                      passes=ok[0],false_placements=ok[1:].sum()))
        print(star,label,d['detail']['duration'],round(d['p'][0],5),ok[0],flush=True)
        if label=='late':
            tests.extend(simulate(fields[0],d,veto,188000+fields[0].scan))
    pd.DataFrame(records).to_csv(ROOT/'bursts.csv',index=False,float_format='%.10g')
    df=pd.DataFrame(tests)
    print(df.groupby(['duration','height'])[['burst','steady']].sum().to_string())
    df.to_csv(ROOT/'burst_injection.csv',index=False)
if __name__=='__main__':main()
