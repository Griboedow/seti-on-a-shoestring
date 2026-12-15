"""Plant a common intensity pattern before interpolation and retest against all competitors."""
from score import (np,pd,ROOT,verify,load,point,offsets,displaced,DISC,GRID,save,rank_null)
from scipy.ndimage import gaussian_filter1d

def pattern(tic):
    rng=np.random.default_rng([90417,int(tic)])
    x=np.arange(-190.,190.01,.25)
    y=gaussian_filter1d(rng.standard_normal(len(x)),3./.25)
    use=(abs(x)>=20.)&(abs(x)<=150.)
    y-=y[use].mean()
    return x,y/np.sqrt(np.mean(y[use]**2))

def noise(a):
    t,flux,scale=a
    use=(t/scale<=-20.)&(t/scale>=-150.)
    if use.sum()<3:return np.nan
    d=np.diff(flux[0,use])[np.diff(t[use])<2.5]
    if len(d)<2:return np.nan
    return 1.4826*np.median(abs(d-np.median(d)))/(np.sqrt(2.)*abs(np.median(flux[0,use])))

def plant(a,xy,frac,shift):
    t,f,k=a
    x=t/k-shift
    add=np.interp(x,*xy,left=0.,right=0.)
    return t,f+np.median(f,axis=1)[:,None]*frac*add,k

def trial(star,competitors):
    a,b=[load(star,k,False) for k in '12']
    init=np.nan if a is None else noise(a)
    ready=np.isfinite(init) and init>0 and b is not None and len(b[0])>0
    xy=pattern(star.tic)
    for lag in (0.,4.):
        for factor in (.5,1.,2.,4.):
            left=right=None
            if ready:
                left=plant(a,xy,init*factor,0.)
                right=plant(b,xy,init*factor,lag)
            front=point(left,right,DISC)['score']
            back=point(left,right,GRID)['score']
            ahead=(competitors.score>front)|((competitors.score==front)&(competitors.tic<star.tic))
            selected=bool(np.isfinite(front) and ahead.sum()<12)
            qualify=selected and front>=.45 and back>=.45
            p=np.nan
            if qualify:
                ref=displaced(left,right,offsets(star.tic,right))
                p=rank_null(back,ref)['adjusted']
            yield dict(tic=star.tic,lag=lag,factor=factor,noise=init,approach=front,departure=back,
                       usable=bool(np.isfinite(front+back)),selected=selected,qualified=qualify,
                       adjusted=p,passed=bool(p<=.05))

def run():
    verify(True)
    assert (ROOT/'tests.csv').is_file()
    sample=pd.read_csv(ROOT/'controls.csv').merge(pd.read_csv(ROOT/'targets.csv'),on='tic')
    ranks=pd.read_csv(ROOT/'ranking.csv').dropna().head(13)
    rows=[]
    for i,r in enumerate(sample.itertuples(),1):
        rows.extend(trial(r,ranks[ranks.tic!=r.tic].head(12)))
        if i%16==0:print(i,flush=True)
    table=pd.DataFrame(rows)
    assert len(table)==256*8
    summary=table.groupby(['lag','factor']).agg(trials=('tic','size'),
        **{k:(k,'sum') for k in ['usable','selected','qualified','passed']}).reset_index()
    verify(True)
    save(table,'injections.csv')
    save(summary,'power.csv')
    print(summary.to_string(index=False))
if __name__=='__main__':run()
