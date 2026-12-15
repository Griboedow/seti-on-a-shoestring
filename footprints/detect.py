"""Fixed-width pulses in raw and corrected two-minute TESS fluxes."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from retrieve import archive,ROOT,verify,pd
import numpy as np
from scipy.special import erf
M=107
STEP=2./1440.
K=np.sqrt(4.*np.log(2.))
DELAYS=[('exact',0.),('early',-1.),('late',1.),('half_width',None)]

def pulse(x,d):
    """Mean unit-peak Gaussian over one exposure, in units of its FWHM."""
    return np.sqrt(np.pi)/(2*K*d)*(erf(K*(x+d/2))-erf(K*(x-d/2)))

def curves(data):
    t=data['time']
    y=np.column_stack([data['pdc'],data['sap']])
    use=(data['flag']==0)&np.isfinite(t)&np.isfinite(y).all(axis=1)
    t,y=t[use],y[use]
    assert (np.diff(t)>0.).all()
    return t,y

def fit(t,y,centre,w,crowd):
    """Unweighted linear fits in batches, allowing for missing cadences."""
    out=np.full((len(centre),2),np.nan)
    k=int(np.ceil(3.1*w/STEP))+2
    ix=np.searchsorted(t,centre)[:,None]+np.arange(-k,k+1)
    valid=(ix>=0)&(ix<len(t))
    ix=ix.clip(0,len(t)-1)
    x=(t[ix]-centre[:,None])/w
    inwin=valid&(abs(x)<=3.)
    good=((inwin&(abs(x)<=.5)).sum(axis=1)>=2)&((inwin&(x<=-1.25)).sum(axis=1)>=3)
    good&=(inwin&(x>=1.25)).sum(axis=1)>=3
    if not good.any():return out
    u=x[good]
    design=np.stack([u**0,u,u*u,pulse(u,STEP/w)],axis=-1)*inwin[good,:,None]
    coeff=np.linalg.pinv(design)@y[ix[good]]
    ratio=coeff[:,3,:]/coeff[:,0,:]/[1.,crowd]
    ratio[(coeff[:,0,:]<=0).any(axis=1)]=np.nan
    out[good]=ratio
    return out

def control(t,y,centre,w,crowd):
    dt=centre-t[np.argmin(abs(t-centre))]
    dt=(dt+.5*STEP)%STEP-.5*STEP
    times=t+dt
    times=times[abs(times-centre)>6.*w]
    z=np.vstack([fit(t,y,times[i:i+768],w,crowd) for i in range(0,len(times),768)])
    score=z.min(axis=1)
    return np.sort(score[np.isfinite(score)])

def verdict(ratio,ref,height):
    if not np.isfinite(ratio).all():return dict(measured=False,passed=False)
    score=ratio.min()
    strong=len(ref)-np.searchsorted(ref,score-1.e-12)
    p=(1.+strong)/(1.+len(ref))
    compatible=(ratio>=height/2.).all() and (ratio<=2.*height).all()
    return dict(measured=True,pdc=ratio[0],sap=ratio[1],compatible=bool(compatible),
                stronger=strong,rank_p=p,adjusted_p=min(1.,p*M),
                passed=bool(compatible and len(ref)>=2140 and p*M<=.05))

def single(r,m):
    summary=dict(tic=r.tic,sector=r.sector,height=r.height,measured=False,passed=False)
    if m.status!='ok':return dict(summary,status=m.status),[]
    path=archive.lcpath(r.tic,r.sector)
    with np.load(path,allow_pickle=False) as data:
        assert data['sha256'].item()==m.sha256
        t,y=curves(data)
    if len(t)<100 or not 0<m.crowd<=1.:return dict(summary,status='no baseline'),[]
    c,w=r.bjd,r.minutes/1440.
    centres=np.array([c,c-r.annual_offset_minutes/1440.])
    value,other=fit(t,y,centres,w,m.crowd)
    ref=control(t,y,c,w,m.crowd)
    result=verdict(value,ref,r.height)
    annual=verdict(other,ref,r.height)
    summary.update(status='ok',controls=len(ref),**result)
    summary.update({'year_'+k:v for k,v in annual.items()})
    injections=[]
    if result['measured']:
        base=np.median(y[abs(t-c)<=3*w],axis=0)
        weights=base*r.height*[1.,m.crowd]
        for kind,minutes in DELAYS:
            dt=w/2. if minutes is None else minutes/1440.
            profile=pulse((t-c-dt)/w,STEP/w)
            trial=y+profile[:,None]*weights
            value=fit(t,trial,centres[:1],w,m.crowd)[0]
            injections.append(dict(tic=r.tic,kind=kind,**verdict(value,ref,r.height)))
    return summary,injections

def run():
    verify()
    d=pd.read_csv(ROOT/'predictions.csv')
    m=pd.read_csv(ROOT/'files.csv').set_index('TICID')
    assert set(d.tic)==set(m.index) and len(d)==len(m)==M
    rows=[]
    tests=[]
    for i,r in enumerate(d.itertuples(),1):
        a,b=single(r,m.loc[r.tic])
        rows.append(a)
        tests.extend(b)
        if i%10==0:print(i,M,sum(x['measured'] for x in rows),flush=True)
    results=pd.DataFrame(rows)
    power=pd.DataFrame(tests)
    for name,q in [('validation',results),('injections',power)]:
        q.to_csv(ROOT/(name+'.csv'),index=False,float_format='%.13g',lineterminator='\n')
    print(results[['measured','compatible','passed','year_measured','year_passed']].sum())
    print(results.nsmallest(3,'rank_p')[['tic','pdc','sap','height','rank_p','adjusted_p']])
    print(power.groupby('kind').passed.sum())
    verify()

if __name__=='__main__':run()
