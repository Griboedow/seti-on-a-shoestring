"""Local discontinuity estimates inward and outward of first contact."""
from dataclasses import asdict
import numpy as np
from eclipse import STEP,Orbit,estimate,scale,require,sep,Skip,wrap

def edges(t,y,orb,j,widths,noise):
    """For each predicted edge fit a step plus a separate cubic per cycle."""
    c=orb.centre(j)
    n=np.arange(np.floor((t[0]-c)/orb.p),np.ceil((t[-1]-c)/orb.p)+1.)
    side=np.array([-1.,1.])
    pred=c+orb.p*n+np.asarray(widths)[:,None,None]*side[:,None]
    k=np.searchsorted(t,pred)
    ix=k[...,None]+np.arange(-6,6)
    inside=(ix>=0)&(ix<len(t))
    ix=np.clip(ix,0,len(t)-1)
    x=(t[ix]-pred[...,None])*side[:,None,None]/STEP
    ok=(abs(x)<6.)&inside
    good=(ok.sum(axis=-1)>=10)&(np.where(ok,abs(x),10.).min(axis=-1)<.70)
    good&=(((x<-.5)&ok).sum(axis=-1)>=4)&(((x>.5)&ok).sum(axis=-1)>=4)
    r=np.where(ok[good],x[good],0.)
    # A contact occurring during a single exposure gives a fractional step.
    m=r/6.
    A=np.stack([m**0,m,m*m,m*m*m,np.clip(r+.5,0.,1.)],axis=-1)*ok[good][...,None]
    weights=np.linalg.pinv(A)[:,-1,:]
    var=np.sum(weights**2,axis=-1)
    jump=np.zeros(pred.shape)
    jump[good]=np.sum(y[ix[good]]*weights,axis=-1)
    factor=np.zeros_like(jump)
    factor[good]=var
    count=good.sum(axis=-1)
    a=jump.sum(axis=-1)/count.clip(min=1)
    scatter=(((jump-a[...,None])**2)*good).sum(axis=-1)/(count-1).clip(min=1)
    se=np.sqrt(np.maximum(noise**2*factor.sum(axis=-1)/count.clip(min=1),scatter)/count.clip(min=1))
    return a,np.where(count>=2,se,np.inf),count

def grid(orb):
    h=orb.half()
    hi=min(2*orb.s-sep(8*STEP,orb.p,orb.b),.92)
    wide=np.arange(h+8*STEP,orb.half(hi),.5*STEP)
    w=sep(wide,orb.p,orb.b)
    narrow=orb.half(2*orb.s-w)
    ok=(narrow>=8*STEP)&(narrow<=h-8*STEP)
    return wide[ok],narrow[ok]

def result(a,e,n):
    z=a/e
    valid=np.isfinite(e).all()
    joint=a.sum()/np.hypot(*e) if valid else 0.
    return dict(pre=a[0],post=a[1],se_pre=e[0],se_post=e[1],
                pre_n=n[0],post_n=n[1],amp=a.mean(),error=np.hypot(*e)/2.,
                score=z.min() if valid else -np.inf,joint=joint,gate=bool(valid and z.min()>=2. and joint>=4.))

def scan(t,y,orb,noise):
    wide,narrow=grid(orb)
    require(len(wide)>0,'no durations')
    choice=None
    for j in [0,1]:
        a,e,n=edges(t,y,orb,j,wide,noise)
        z=np.where((n>=2).all(axis=1),(a/e).min(axis=1),-np.inf)
        k=z.argmax()
        if np.isfinite(z[k]) and (choice is None or z[k]>choice['score']):
            choice=dict(j=j,wide=wide[k],narrow=narrow[k],trials=len(wide)*2,**result(a[k],e[k],n[k]))
    require(choice is not None,'few cycles')
    return choice

def learn(t,y,row,mid):
    rec=dict(tic=row.tic,sector=row.sector,points=len(t))
    try:
        require(len(y)>=800,'few points')
        ref=np.median(y)
        require(ref>0,'nonpositive flux')
        rec.update(ref=ref)
        orbit,diagnostic=estimate(t,y/ref,row,mid)
        rec.update(asdict(orbit),**diagnostic)
        choice=scan(t,y/ref,orbit,diagnostic['noise'])
        rec['initial_s']=orbit.s
        # A step biases the fitted stellar contact. Undo the inferred loss twice
        # on training data only, keeping the outer half-duration fixed.
        if choice['gate']:
            j=choice['j']
            w=choice['wide']
            for _ in range(2):
                corrected=y/ref
                for m,width in [(j,w),(1-j,choice['narrow'])]:
                    dt=abs(wrap((t-orbit.centre(m))/orbit.p))*orbit.p
                    corrected+=choice['amp']*np.clip((width-dt)/STEP+.5,0.,1.)
                orbit,_=estimate(t,corrected,row,mid)
                pred=2*orbit.s-sep(w,orbit.p,orbit.b)
                h=orbit.half(pred)
                require(w-orbit.half()>=7.999*STEP and 8*STEP<=h<=orbit.half()-8*STEP,'revised geometry')
                a,e,n=edges(t,y/ref,orbit,j,[w],diagnostic['noise'])
                require(n.min()>=2,'revised coverage')
                choice.update(narrow=h,**result(a[0],e[0],n[0]))
            rec.update(asdict(orbit))
        return dict(**rec,status='ok',**choice)
    except Skip as exc:
        return dict(**rec,status=str(exc),gate=False)

def read_orbit(row):
    return Orbit(*(getattr(row,k) for k in ('p','a','c','b','s','k')))

def metrics(t,y,row,offsets=(0.,)):
    orbit=read_orbit(row)
    noise=scale(t,y/row.ref)
    out={}
    for kind,j,width in [('outer',int(row.j),row.wide),('inner',1-int(row.j),row.narrow)]:
        a,e,n=edges(t,y/row.ref,orbit,j,width+np.asarray(offsets)*STEP,noise)
        out[kind]=[result(*x) for x in zip(a,e,n)]
    return out

def validate(t,y,row):
    rec=dict(tic=row.tic,sector=row.sector,points=len(t),early_gate=row.gate)
    try:
        require(len(y)>=800,'few points')
        pair=metrics(t,y,row)
        z=[(row.amp,row.error)]
        passed=bool(row.gate)
        for tag,v in pair.items():
            r=v[0]
            rec.update({tag+'_'+key:value for key,value in r.items()})
            passed&=r['gate']
            z.append((r['amp'],r['error']))
        dist=[abs(a-b)/np.hypot(e,f) for i,(a,e) in enumerate(z) for b,f in z[:i]]
        return dict(**rec,status='ok',disagreement=max(dist),passed=passed and max(dist)<=3.)
    except Skip as exc:
        return dict(**rec,status=str(exc),passed=False)
