"""Verify simultaneous signs and phase dependence of each required band."""
from score import (np,pd,ROOT,clean,curve,verify,save,REPS,masks,valid,summary,sys,time)

def paired(s):
    mid,left,right=masks(s,s.phase)
    y=s.flux
    shoulders=np.stack([np.median(y[side],axis=0) for side in (left,right)])
    margins=(shoulders[:,None,:]-y[mid][None,:,:])*[1.,-1.]
    weakest=margins.min(axis=(0,2))
    visits=len(np.unique(s.visit[mid][weakest>=.025]))
    return dict(paired=float(np.median(weakest)),visits=visits,
                same_scan=bool(np.median(weakest)>=.025 and visits>=3))

def bands(s,parts):
    mid,left,right=parts
    y=s.flux
    a,b,c=(np.median(y[mask],axis=0) for mask in parts)
    scatter=1.4826*np.median(np.vstack([abs(y[left]-b),abs(y[right]-c)]),axis=0)
    scale=np.maximum(scatter,np.median(s.noise,axis=0))
    factor=np.sqrt(1./mid.sum()+1./np.array([left.sum(),right.sum()]))
    z=(np.array([b-a,c-a])*[1.,-1.])/(scale[None,:]*factor[:,None])
    return np.min(z,axis=0)

def shifts(s):
    actual=bands(s,masks(s,s.phase))
    obs=np.r_[actual.min(),actual]
    rng=np.random.default_rng(s.sid^263007)
    count=0
    strong=np.zeros(3,dtype=int)
    for _ in range(REPS):
        phi=(s.phase+rng.random(s.visit.max()+1)[s.visit]+.5)%1.-.5
        a=masks(s,phi)
        if not valid(s,a):continue
        count+=1
        z=bands(s,a)
        strong+=np.r_[z.min(),z]>=obs-1.e-12
    p,p1,p2=(strong+1.)/(count+1.)
    return dict(valid=count,ties_or_stronger=strong[0],p=p,p1=p1,p2=p2,
                separate=bool(count>=1024 and 12*max(p1,p2)<=.05))

def selected(side,ids):
    out={}
    for chunk in pd.read_csv(ROOT/f'{side}_files.csv').itertuples():
        for sid,q,med in clean(chunk):
            if sid in ids:
                assert sid not in out
                boundary=q.mjd.max() if side=='early' else q.mjd.min()
                out[sid]=(curve(sid,q,med),boundary)
    return out

def run():
    verify()
    d=pd.read_csv(ROOT/'validation.csv')
    ids=set(d.source_id)
    first,last=[selected(name,ids) for name in ('early','late')]
    rows=[]
    for r in d.itertuples():
        k=r.source_id
        a,t=first[k]
        row=dict(source_id=k,**{'early_'+x:v for x,v in paired(a).items()},strict=False)
        if k in last:
            b,u=last[k]
            row.update(gap_days=u-t)
            if summary(b)['eligible']:
                check=shifts(b)
                np.testing.assert_allclose(check['p'],r.p,atol=1.e-12)
                row.update(check)
                row.update({'late_'+x:v for x,v in paired(b).items()})
                row.update(strict=bool(r.passed and row['early_same_scan'] and row['late_same_scan']
                                      and check['separate'] and u-t>3.))
        rows.append(row)
    save(pd.DataFrame(rows),'paired.csv')
    print('Strict repetitions',sum(r['strict'] for r in rows),'of',len(rows))
    verify()

if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'validation.csv').exists():time.sleep(60)
    run()
