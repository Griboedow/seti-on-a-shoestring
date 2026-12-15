"""Refit the published velocities against a transit-anchored five-orbit model."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from core import ROOT,transit,rvshape

SIGNALS=['b','c','d','f','h']


def fit(frame,free_b=False,extra=True,holdout=False,signals=SIGNALS,validation=None):
    df=frame.dropna(subset=['rv','error','bjd']).copy()
    t=df.bjd.values-2450000.
    inst=df.instrument.to_numpy()
    y=df.rv.to_numpy().copy()
    err=df.error.to_numpy()
    allowed=np.ones(len(df),bool)
    if holdout:allowed &= ~((t>=7600)&(t<=7810))
    stellar=[]
    base=np.zeros(len(y))
    for label in sorted(set(inst)):
        q=inst==label
        base[q]=np.median(y[q&allowed])
        stellar.extend([q.astype(float),q*(t-t[q&allowed].mean())/(np.ptp(t[q&allowed])/2)])
        x=df.activity.to_numpy().copy()
        if np.sum(np.isfinite(x[q&allowed]))>10:
            x=(x-np.nanmedian(x[q&allowed]))/np.nanstd(x[q&allowed])
            stellar.append(np.where(q,np.clip(np.nan_to_num(x),-4,4),0))
    if extra:
        # Keep the 192 d candidate and the 43.5 d activity signal as nuisances.
        for p in (192.32,43.475):
            stellar.extend([np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)])
    X=np.column_stack(stellar)
    ref=pd.read_csv(ROOT/'signals.csv').set_index('Signal')
    names=[];x0=[];lower=[];upper=[]
    def add(name,x,lo,hi):
        names.append(name)
        x0.append(x)
        lower.append(lo)
        upper.append(hi)
    for k in signals:
        r=ref.loc[k]
        add(k+'_K',r.K,.1,15.)
        if k!='b' or free_b:
            h,j=(.062*np.cos(np.deg2rad(70)),.062*np.sin(np.deg2rad(70))) if k=='c' else (r.e*np.cos(r.omega),r.e*np.sin(r.omega))
            add(k+'_ec',h,-.4,.4)
            add(k+'_es',j,-.4,.4)
        if k not in ('b','c'):
            # Broad phase basins centred on the Harada et al. solution.
            width={'d':.12,'f':.08,'h':180.}[k]
            add(k+'_P',r.Per,r.Per-width,r.Per+width)
            add(k+'_Tc',r.Tc-2450000.,r.Tc-2450000.-.3*r.Per,r.Tc-2450000.+.3*r.Per)
    nv=len(names)
    for l in range(X.shape[1]):add('nuisance_'+str(l),0.,-50.,50.)
    def components(x):
        a=dict(zip(names,x))
        parts={}
        for k in signals:
            if k in ('b','c'):
                period,epoch,inc=transit(k)
            else:period,epoch,inc=a[k+'_P'],a[k+'_Tc'],np.pi/2
            ec,es=a.get(k+'_ec',0.),a.get(k+'_es',0.)
            parts[k]=a[k+'_K']*rvshape(t,period,epoch,ec,es,inc)
        return parts
    def model(x):
        return base+X@x[nv:]+sum(components(x).values())
    def residual(x):
        # Mild shrinkage protects low-S/N eccentricity vectors against large
        # spurious directions. No RV amplitude priors are added.
        regular=[x[i]/.18 for i,key in enumerate(names[:nv]) if key.endswith(('_ec','_es'))]
        return np.r_[((model(x)-y)/sigma)[allowed],regular]
    jitter=np.full(len(y),2.)
    for _ in range(3):
        sigma=np.hypot(err,jitter)
        opt=least_squares(residual,x0,bounds=(lower,upper),x_scale='jac',loss='soft_l1',f_scale=2.,
                          ftol=2e-8,xtol=1e-12,max_nfev=100)
        x0=opt.x
        raw=y-model(x0)
        for label in sorted(set(inst)):
            mask=(inst==label)&allowed
            sd=1.4826*np.median(abs(raw[mask]-np.median(raw[mask])))
            jitter[inst==label]=np.sqrt(max(.3**2,sd**2-np.median(err[mask])**2))
    # Approximate cluster-robust uncertainty by ten-day groups of measurements.
    J=opt.jac
    inv=np.linalg.pinv(J.T@J)
    score=J[:allowed.sum()]*np.clip(opt.fun[:allowed.sum(),None],-3.,3.)
    _,group=np.unique(np.floor(t[allowed]/10),return_inverse=True)
    bytime=np.zeros((group.max()+1,len(x0)))
    np.add.at(bytime,group,score)
    sandwich=inv@(bytime.T@bytime)@inv
    # Retain the larger marginal errors and the correlations of the smooth fit.
    factor=np.maximum(1.,np.sqrt(np.diag(sandwich)/np.diag(inv)))
    cov=inv*factor[:,None]*factor[None,:]
    rec={k:float(v) for k,v in zip(names[:nv],x0[:nv])}
    info=dict(names=names[:nv],values=rec,covariance=cov[:nv,:nv].tolist(),
              sd=dict(zip(names[:nv],np.sqrt(np.diag(cov)[:nv]).tolist())),
              n=int(allowed.sum()),jitter={k:float(jitter[inst==k][0]) for k in sorted(set(inst))},
              rms=float(np.std(raw[allowed])),val_n=int((~allowed).sum()))
    if holdout:
        predicted=model(x0)
        components_out=components(x0)
        if validation is not None:
            validation['predicted']=predicted[~allowed]
            for body,part in components_out.items():
                validation[body]=part[~allowed]
        for k in ['all','no_planets','no_outer']:
            adjust={'all':0.,'no_planets':sum(components_out.values()),
                    'no_outer':sum(components_out.get(z,0.) for z in ['d','f','h'])}[k]
            info['holdout_'+k+'_rms']=float(np.sqrt(np.mean((y-predicted+adjust)[~allowed]**2)))
    return info


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'cache/refit.json',
                        help='Keep the frozen search parameters intact by default.')
    output=parser.parse_args().output
    output.parent.mkdir(exist_ok=True,parents=True)
    df=pd.read_csv(ROOT/'rv.csv')
    outputs={}
    for key,options in [('nominal',{}),('holdout',dict(holdout=True)),
                        ('free_b',dict(free_b=True)),('no_sinusoids',dict(extra=False))]:
        info=fit(df,**options)
        outputs[key]=info
        print(key,{k:round(v,5) for k,v in info['values'].items()},flush=True)
        print('SD',{k:round(v,5) for k,v in info['sd'].items()},flush=True)
        if key=='holdout':print({k:v for k,v in info.items() if k.startswith('holdout')})
    output.write_text(json.dumps(outputs,indent=2,allow_nan=False)+'\n')
