"""Profile a variable achromatic companion at arbitrary separation or nearby frequency."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from measure import N,HERE,PROJECT,load,path,extended,solve
from controls import orbit


def vector(beta,shift):
    c=beta[...,0,:1]
    s=beta[...,1,:1]
    u=beta[...,0,1:]-shift[0]
    v=beta[...,1,1:]-shift[1]
    return (c*v-s*u)/(c*c+s*s)


def line_hits(angles,widths):
    # A nonempty intersection must contain the boundary of at least one arc,
    # unless the whole circle is allowed. Check modulo 180 degrees.
    a=np.asarray(angles)
    w=np.asarray(widths)
    ends=np.r_[a+w,a-w]
    dist=abs((ends[:,None]-a+90)%180-90)
    return int(np.max(np.sum(dist<=w+1e-10,axis=1)))


def nearby(design,freq,axis,base):
    # Remove separate local trends and pointing from all columns, then
    # estimate one global nuisance amplitude per sine/cosine and harmonic.
    t=np.concatenate([b[0] for b in design])
    n=len(t)
    off=t-t.mean()
    table=np.concatenate([b[1] for b in design])
    def remove(a):
        out=a.copy()
        idx=0
        for times,_,q in design:
            z=out[idx:idx+len(times)]
            z-=q@(q.T@z)
            idx+=len(times)
        assert idx==n
        return out
    data=remove(table)
    w,y=data[:,:4],data[:,4:]
    def fit(b):
        beta=np.linalg.solve(b.T@b,b.T@y)
        err=y[:,0]-b@beta[:,0]
        return beta[:4],err@err
    beta,sse=fit(w)
    np.testing.assert_allclose(base,beta,atol=1e-10)
    orig=vector(beta,np.zeros((2,2)))@axis
    def trial(f):
        extra=np.column_stack([trig(2*np.pi*f*j*off) for j in (1,2,3,4) for trig in (np.cos,np.sin)])
        b,e=fit(np.column_stack((w,remove(extra))))
        val=vector(b,np.zeros((2,2)))@axis
        return dict(f=f,delta=f-freq,H=val,H0=orig,ratio=val/orig,improvement=1-e/sse)
    delta=np.linspace(1/np.ptp(t),.3,151)
    grid=pd.DataFrame([trial(f) for f in freq+np.r_[-delta[::-1],delta]])
    assert np.min(grid.improvement)>-1e-10
    for label,idx in [("best_flux",grid.improvement.idxmax()),("least_H",grid.H.abs().idxmin())]:
        yield dict(case=label,**grid.loc[idx].to_dict())
    yield dict(case="selected_control",**trial(3.286))


def run():
    rng=np.random.default_rng(814625)
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    projected=orbit(clock)
    flares=HERE.parent/"flares"
    moments=pd.concat([pd.read_csv(flares/(p+"axes.csv")) for p in ("","later_")])
    events=pd.concat([pd.read_csv(flares/(p+"events.csv")) for p in ("","later_")])
    rows,scans=[],[]
    for label,pointing in [("main",True),("raw",False)]:
        for sector in (19,20,59,60,73):
            t,data,center,_=load(sector)
            starts=events[events.sector==sector].time.values
            crowd=fits.getheader(path(sector),1)["CROWDSAP"]
            j=WCS(fits.getheader(path(sector),2),naxis=2).celestial.pixel_scale_matrix*3600
            shift=projected@np.linalg.inv(j).T*crowd/1000
            blocks=extended(t,data,center,clock,starts,pointing,2)
            w=rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=N)
            b=solve(blocks.sum(axis=0))
            boot=solve(np.einsum("ni,ijk->njk",w,blocks))
            for scale in (1,0,2):
                vec=vector(b,shift*scale)@j.T
                sim=vector(boot,shift*scale)@j.T
                radius=np.quantile(np.linalg.norm(sim-vec,axis=1),.99)
                length=np.linalg.norm(vec)
                halfwidth=np.degrees(np.arcsin(min(1,radius/length)))
                angle=np.degrees(np.arctan2(*vec))%180
                rows.append(dict(case=label,sector=sector,scale=scale,east=vec[0],north=vec[1],
                                 length=length,radius99=radius,PA=angle,halfwidth=halfwidth))
            if pointing:
                ref=moments.query('sector==@sector and signal=="pooled"').iloc[0]
                axis=np.array([ref.axis_col,ref.axis_row])
                design=extended(t,data,center,clock,starts,pointing,2,design=True)
                for case in nearby(design,1/clock.period,axis,b):
                    scans.append(dict(sector=sector,**case))
    out=pd.DataFrame(rows)
    for (name,scale),group in out.groupby(["case","scale"]):
        best=line_hits(group.PA,group.halfwidth)
        out.loc[group.index,"max_compatible"]=best
        print(name,scale,best)
    out.max_compatible=out.max_compatible.astype(int)
    print(out.query("case=='main' and scale==1").to_string(index=False))
    out.to_csv("blend.csv",index=False,float_format="%.9g")
    grid=pd.DataFrame(scans)
    ref=pd.read_csv("quadratures.csv").query("case=='main' and channel=='along'")
    np.testing.assert_allclose(grid.H0.values.reshape(-1,3)[:,0],ref.H.values,rtol=2e-7)
    print(grid.to_string(index=False))
    grid.to_csv("nearby.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    run()
