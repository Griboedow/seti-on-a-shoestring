"""Remove constant images before estimating background noise at the predicted position."""
from windows import ROOT,verify,np,pd,save,get,sys,hashlib,json
from measure import X,Y,mad
from scipy.stats import binomtest

def aligned(a,j,k):
    z=a[k][j].astype(float)
    if k=='mask':
        z=z.astype(bool)
    dx,dy=(int(a[b][j]-a[b][6]) for b in ('x0','y0'))
    shifted=np.roll(z,(dy,dx),axis=(0,1))
    invalid=(X-dx<0)|(X-dx>=21)|(Y-dy<0)|(Y-dy>=21)
    shifted[invalid]=True if k=='mask' else np.nan
    return shifted

def fit(a,r,shift=0,sky_only=False):
    t=r.tdb+shift
    if not (a['start'][6]+2/86400.<=t+r.lo_sec/86400. and a['end'][6]-2/86400.>=t+r.hi_sec/86400.):
        return dict(reason='timing')
    x,y=X-a['x'][6],Y-a['y'][6]
    rad=np.hypot(x,y)
    use=(a['quality']==0)&np.isfinite(a['x']+a['y'])&(abs(a['time']-a['time'][6])<=3.5/24.)
    if not use[6]:
        return dict(reason='central mask')
    data={}
    for j in np.flatnonzero(use):
        if abs(a['x0'][j]-a['x0'][6])+abs(a['y0'][j]-a['y0'][6])>2:
            continue
        bad=aligned(a,j,'mask')
        if bad[rad<=3.].any():
            continue
        data[j]=(aligned(a,j,'flux'),aligned(a,j,'err'),bad)
    if 6 not in data:
        return dict(reason='central pixels')
    sides=[[j for j in data if j<6],[j for j in data if j>6]]
    n=min(map(len,sides))
    if n<4:
        return dict(reason='baseline')
    flanks=sides[0]+sides[1]
    ref=np.median([data[j][0] for j in flanks],axis=0)
    gy,gx=np.gradient(ref)
    design=np.stack([np.ones_like(x),x,y,ref-np.nanmedian(ref),gx,gy],axis=-1)
    if sky_only:
        design=design[:,:,:3]
    good=np.isfinite(design).all(-1)&~np.logical_or.reduce([f[2] for f in data.values()])
    if not good[rad<=2.4].all():
        return dict(reason='template')
    # One aperture on the same detector coordinates in every frame.
    w=np.where(rad<=2.,1.,0.)
    mask=good&(rad>3.)&(rad<9.5)
    if mask.sum()<100:
        return dict(reason='sky')
    coeff=np.sum(design[w>0],axis=0)
    def score(f,e):
        diff=f-ref
        use=mask.copy()
        for _ in range(3):
            if use.sum()<50:
                return np.nan,np.inf
            m=design[use]/e[use,None]
            b,*_=np.linalg.lstsq(m,diff[use]/e[use],rcond=1e-10)
            residual=diff-design@b
            unit=residual[use]/e[use]
            use=mask&(np.abs(residual/e-np.median(unit))<=4.*max(mad(unit),1.))
        nuisance=coeff@np.linalg.pinv(m.T@m)@coeff
        error=np.sqrt(np.sum(e[w>0]**2)+max(0.,nuisance))
        return residual[w>0].sum(),error
    d={j:score(v[0],v[1]) for j,v in data.items()}
    if not np.isfinite(list(d.values())).all():
        return dict(reason='fit')
    y1,y2=[np.array([d[j][0] for j in flank]) for flank in sides]
    c1,c2=np.median(y1),np.median(y2)
    f,err=d[6]
    rms=max(mad(np.r_[y1-c1,y2-c2]),err)*np.sqrt(1+np.pi/(2.*n))
    if not (np.isfinite(rms) and rms>0 and np.isfinite(f+c1+c2)):
        return dict(reason='noise')
    low,high=(f-max(c1,c2))/rms,(f-min(c1,c2))/rms
    kernel=np.exp(-.5*(rad/.9)**2)
    inj=kernel/kernel.sum()*2*r.forecast
    y0,e0,_=data[6]
    tests={}
    for gain in [1,5,20]:
        plant=score(y0+inj*gain,e0)[0]
        tests[f'added{gain}']=(plant-f)/rms
        tests[f'recovered{gain}']=low<5 and (plant-max(c1,c2))/rms>=5
    pred=r.forecast/rms
    return dict(reason='ok',signal=f-.5*(c1+c2),noise=rms,low=low,high=high,predicted=pred,
                bright=bool(low>=5),testable=bool(pred>=5),
                missing=bool(pred>=5 and pred-high>=5 and tests['recovered1']),**tests)

def run(sky_only=False):
    verify()
    files=pd.concat([pd.read_csv(ROOT/'images.csv',keep_default_na=False).assign(shift=0),
                     pd.read_csv(ROOT/'windows_files.csv',keep_default_na=False)])
    suffix="_sky" if sky_only else ""
    rows=[]
    for r in pd.read_csv(ROOT/'windows.csv').itertuples():
        for shift in (0,r.shift):
            a=get(r,shift)
            recorded=files[(files.source_id==r.source_id)&(files.event==r.event)&(files['shift']==shift)]
            assert a['sha256'].tolist()==recorded.sha256.tolist()
            rows.append(dict(source_id=r.source_id,event=r.event,held=r.held,shift=shift,
                             **fit(a,r,shift,sky_only)))
    d=pd.DataFrame(rows)
    save(d,f'differences{suffix}.csv')
    summaries=[]
    for held,g in d.groupby('held'):
        keys=['source_id','event']
        h=g[g.reason=='ok']
        on=h[h['shift']==0].set_index(keys)
        off=h[h['shift']!=0].set_index(keys)
        p=on.join(off,how='inner',rsuffix='_control')
        u=(p.bright.eq(True)&p.bright_control.eq(False)).sum()
        v=(p.bright.eq(False)&p.bright_control.eq(True)).sum()
        both=(p.bright.eq(True)&p.bright_control.eq(True)).sum()
        summaries.append(dict(held=held,total=len(g)//2,usable=len(on),control=len(off),pairs=len(p),
                 visible=int(on.bright.eq(True).sum()),on_only=u,off_only=v,both=both,
                 sign_p=binomtest(u,u+v,alternative='greater').pvalue if u+v else 1.,
                 testable=int(on.testable.eq(True).sum()),missing=int(on.missing.eq(True).sum()),
                 best=on.predicted.max(),new1=int(on.recovered1.eq(True).sum()),new5=int(on.recovered5.eq(True).sum()),
                 new20=int(on.recovered20.eq(True).sum())))
    z=pd.DataFrame(summaries)
    print(z.to_string(index=False))
    save(z,f'comparison{suffix}.csv')
    verify()

if __name__=='__main__':
    run()
    run(True)
