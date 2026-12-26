"""Recover the phase quadrature of the optical first moments of LHS 1817."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from astropy.io import fits

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"flares"))
from double import measures
from positions import path,load
from extract import PROJECT,baseline

N=20000


def extended(t,data,center,clock,events,corrected,order,*,days=2.,clip=.01,window=30,bg=None,
             reference=False,design=False):
    angle=2*np.pi*(t-clock.epoch)/clock.period
    waves=np.column_stack([trig(angle*j) for j in range(1,order+1) for trig in (np.cos,np.sin)])
    sap=data[:,0]/np.median(data[:,0])
    x=data[:,1:3]-center-corrected*data[:,3:5]
    y=np.column_stack((sap,sap[:,None]*x))
    if reference:
        # Keep the actual SAP flux and time sampling, but impose one fixed
        # effective position plus constant and slow detector terms.
        y[:,1:]=sap[:,None]*np.array([.15,-.20])+np.median(x,axis=0)+.001*(t-t.mean())[:,None]
    cadence=int(round(86400*np.median(np.diff(t))))
    use=abs(sap/baseline(t,sap,1800//cadence).ravel()-1)<clip
    for event in events:
        use&=abs(t-event)>window/1440
    blocks=((t-t[0])/days).astype(int)
    out=[]
    for block in np.unique(blocks):
        ok=(blocks==block)&use
        if ok.sum()<36000//cadence:
            continue
        dt=t[ok]-np.mean(t[ok])
        dw=np.column_stack((np.ones(len(dt)),dt,dt**2))
        if corrected:
            dw=np.column_stack((dw,data[ok,3:5]))
        if bg is not None:
            dw=np.column_stack((dw,bg[ok]))
        m=np.column_stack((waves[ok],y[ok]))
        if design:
            out.append((t[ok],m,np.linalg.qr(dw)[0]))
            continue
        resid=m-dw@np.linalg.lstsq(dw,m,rcond=None)[0]
        out.append(resid[:,:2*order].T@resid)
    if design:
        return out
    out=np.array(out)
    if order==2 and days==2 and clip==.01 and window==30 and bg is None and not reference:
        ref=measures(t,data,center,clock,events,corrected)
        np.testing.assert_allclose(ref[:,:,:7],out,atol=2e-10)
    return out


def solve(m):
    n=m.shape[-2]
    return np.linalg.solve(m[...,:n],m[...,n:])


def metrics(beta,axis,beam):
    c=beta[...,0,0]
    s=beta[...,1,0]
    u=beta[...,0,1:]@axis
    v=beta[...,1,1:]@axis
    h=(c*v-s*u)/(c*c+s*s)
    p=u/c
    q_minus_p=(v-s*p)/beam
    np.testing.assert_allclose(q_minus_p,h*(c*c+s*s)/(c*beam),atol=1e-10)
    return h,q_minus_p


def evaluate(b,draws,axis,beam):
    h,d=metrics(b,axis,beam)
    hboot,dboot=metrics(draws,axis,beam)
    c,s=b[:2,0]
    res=dict(H=h,H_sd=hboot.std(),low99=np.quantile(hboot,.005),high99=np.quantile(hboot,.995),
             low95=np.quantile(hboot,.025),high95=np.quantile(hboot,.975),
             q_minus_p=d,sd=dboot.std(),q_low95=np.quantile(dboot,.025),q_high95=np.quantile(dboot,.975))
    # Add a new sinusoidal moment with no change in total flux.
    target=.05
    add=b.copy()
    add[1,1:]+=beam*target*axis
    h_add,d_add=metrics(add,axis,beam)
    np.testing.assert_allclose(d_add-d,target,atol=1e-12)
    residual=hboot-h
    lo,hi=np.quantile(residual,[.005,.995])
    res.update(false=np.mean((residual>hi)|(residual<lo)),
               recover=np.mean(((residual+h_add-h)>hi)|((residual+h_add-h)<lo)),
               H_inj=h_add-h)
    return res,dboot


def run():
    rng=np.random.default_rng(814625)
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    flares=HERE.parent/"flares"
    moments=pd.concat([pd.read_csv(flares/(p+"axes.csv")) for p in ("","later_")])
    events=pd.concat([pd.read_csv(flares/(p+"events.csv")) for p in ("","later_")])
    rows,summary=[],[]
    for case,pointing,order in [("main",True,2),("raw",False,2),("four",True,4)]:
        sector_draws=[[],[]]
        for sector in (19,20,59,60,73):
            t,data,center,_=load(sector)
            starts=events[events.sector==sector].time.values
            blocks=extended(t,data,center,clock,starts,pointing,order)
            beam=fits.getheader(path(sector),1)["CROWDSAP"]*.003106
            w=rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=N)
            b=solve(blocks.sum(axis=0))
            boot=solve(np.einsum("ni,ijk->njk",w,blocks))
            assert np.all(np.sign(boot[:,0,0])==np.sign(b[0,0]))
            ref=moments.query('sector==@sector and signal=="pooled"').iloc[0]
            axis=np.array([ref.axis_col,ref.axis_row])
            scale=axis@[ref.col,ref.row]
            # Forward-projected component must agree with the earlier results.
            first=moments[(moments.signal=="first")&(moments.corrected==pointing)&(moments.sector==sector)].iloc[0]
            coord=(b[:2,0]@b[:2,1:])/(b[:2,0]@b[:2,0])-b[2,1:]/b[2,0]
            if order==2:
                np.testing.assert_allclose(coord,[first.col,first.row],atol=1e-7)
            for k,v in enumerate([axis,np.array([-axis[1],axis[0]])]):
                result,sim=evaluate(b,boot,v,beam)
                rows.append(dict(case=case,sector=sector,channel=("along","across")[k],
                                 blocks=len(blocks),C=b[0,0],S=b[1,0],B=beam,flare_scale=scale,
                                 **result,relative=result["q_minus_p"]/scale))
                sector_draws[k].append(sim)
        for k,name in enumerate(("along","across")):
            table=pd.DataFrame(rows).query("case==@case and channel==@name")
            samples=np.array(sector_draws[k]).mean(axis=0)
            x=table.q_minus_p.mean()
            spread=np.std(samples)
            summary.append(dict(case=case,channel=name,positive=(table.q_minus_p>0).sum(),
                                mean=x,sd=spread,ratio=x/spread,lo95=np.quantile(samples,.025),
                                hi95=np.quantile(samples,.975),
                                any99=((table.low99>0)|(table.high99<0)).sum(),
                                simultaneous_sensitivity=1-np.prod(1-table.recover)))
    table=pd.DataFrame(rows)
    combined=pd.DataFrame(summary)
    print(table.query('case=="main"').to_string(index=False))
    print(combined.to_string(index=False))
    table.to_csv("quadratures.csv",index=False,float_format="%.9g")
    combined.to_csv("averages.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    run()
