"""Predict independent spatial modes of the orbital modulation from flare images."""
from pathlib import Path
import hashlib
import sys

from astropy.io import fits
import numpy as np
import pandas as pd

from fetch import ROOT,PROJECT,CACHE,MANIFEST

sys.path.insert(0,str(ROOT.parent/"quadrature"))
from measure import extended,load,path
from positions import fit as flare_fit

N=4096


def coefficients(sector):
    axes=pd.concat([pd.read_csv(ROOT.parent/"flares"/name) for name in ("axes.csv","later_axes.csv")])
    s=axes.query("sector==@sector and corrected").set_index("signal")
    first=s.loc["first"]
    denom=s.loc["pooled"]
    axis=np.array([first.axis_col,first.axis_row])
    offsets=np.array([axis@[p.col,p.row] for p in (denom,first)])
    quadrature=pd.read_csv(ROOT.parent/"quadrature/quadratures.csv")
    h=quadrature.query("sector==@sector and case=='main' and channel=='along'").H.iat[0]
    return axis,np.r_[offsets,h]


def read(rec,t,data,mask):
    name=CACHE/Path(rec.url).name
    assert hashlib.sha256(name.read_bytes()).hexdigest()==rec.sha256
    with fits.open(name) as a:
        d=a[1].data
        time=d["TIME"].astype(float)+a[1].header["BJDREFI"]+a[1].header.get("BJDREFF",0.)
        use=(d["QUALITY"]==0)&np.isfinite(time)
        ids=np.argwhere(use).ravel()[np.searchsorted(time[use],t)]
        np.testing.assert_allclose(time[ids],t,atol=1e-8,rtol=0)
        aper=(a[2].data&2)>0
        np.testing.assert_array_equal(aper, (fits.getdata(path(rec.sector),2)&2)>0)
        grid=np.indices(aper.shape)[::-1].reshape(2,-1).T
        origin=grid[aper.ravel()][0]-mask[0]
        np.testing.assert_allclose(grid[aper.ravel()]-origin,mask,atol=1e-6)
        cube=d["FLUX"][ids].astype(float).reshape(len(t),-1)
    valid=np.all(np.isfinite(cube),axis=0)
    assert valid[aper.ravel()].all()
    inside=aper.ravel()[valid]
    flux=cube[:,valid]
    err=np.max(abs(flux[:,inside].sum(axis=1)-data[:,0]))/np.median(data[:,0])
    xy=flux[:,inside]@mask/flux[:,inside].sum(axis=1,keepdims=True)
    assert err<1e-5,err
    return flux,inside,grid[valid],xy,err*1e6


def flare(t,flux,inside,starts,gap=5.):
    # Flux-weighted first-moment fit from flares/positions.py, one column per pixel.
    num,den=0,0
    events=0
    cadence=int(round(86400*np.median(np.diff(t[:100]))))
    for start in starts:
        ok=abs(t-start)<60/1440
        dt=(t[ok]-start)*1440
        base=(dt<-gap)|(dt>30)
        use=(dt>-.1)&(dt<9.5)
        if base.sum()<1800//cadence or use.sum()!=600//cadence:
            continue
        x=np.column_stack((np.ones(len(dt)),dt))
        pred=x@np.linalg.lstsq(x[base],flux[ok][base],rcond=None)[0]
        residual=(flux[ok]-pred)[use]
        extra=residual[:,inside].sum(axis=1)
        num+=extra@residual
        den+=extra@extra
        events+=1
    assert events
    return num/den,events


def blocks(t,data,c,clock,starts,flux,window):
    design=extended(t,data,c,clock,starts,True,2,window=window,design=True)
    stats=[]
    for times,m,q in design:
        ids=np.searchsorted(t,times)
        np.testing.assert_array_equal(t[ids],times)
        x=m[:,:4]
        x=x-q@(q.T@x)
        y=flux[ids]/np.median(data[:,0])
        stats.append(np.column_stack((x.T@x,x.T@y)))
    return np.stack(stats)


def images(stats,inside):
    beta=np.linalg.solve(stats[...,:4],stats[...,4:])
    c,s,d=[beta[...,i,:] for i in range(3)]
    C,S,D=[u[...,inside].sum(axis=-1,keepdims=True) for u in (c,s,d)]
    P=(C*c+S*s)/(C*C+S*S)
    H=(C*s-S*c)/(C*C+S*S)
    out=np.stack((d/D,P-d/D,H),axis=-2)
    assert np.isfinite(out).all()
    np.testing.assert_allclose(out[...,inside].sum(axis=-1)-[1.,0.,0.],0,atol=1e-8)
    return out,D[...,0]


def project(points):
    v=np.column_stack((np.ones(len(points)),points))
    assert np.linalg.matrix_rank(v)==3
    return np.eye(len(v))-v@np.linalg.pinv(v)


def extract(fold,reference,factor):
    # Fold axis comes first, signal axis second to last. The template for
    # either fold uses the distant fold's second cosine.
    template=reference-fold[::-1,...,0,:]
    pred=template[...,None,:]*factor[:,None]
    obs=fold[...,1:,:]
    return pred,obs


def norm(v):
    return np.sum(v*v,axis=(0,-1))


def delta(pred,obs):
    return norm(obs)-norm(obs-pred)


def compare(fold,sampled,full,light,factors,zone,idx,grid):
    proj=project(grid[idx])
    np.testing.assert_allclose(proj@proj,proj,atol=1e-12)
    full=full[:,idx]@proj
    folds=fold[...,idx]@proj
    draws=sampled[...,idx]@proj
    reference=light[idx]@proj
    template=reference-full[0]
    pre,y=extract(folds,reference,factors)
    bp,by=extract(draws,reference,factors)
    expected=template*factors[:,None]
    # Center at the pooled second image. Retain the joint fluctuations of
    # each fold's predicted template and measurement from resampling.
    simulation=bp-pre[:,None]+expected
    noise=by-y[:,None]
    no=delta(simulation,noise)
    yes=delta(simulation,noise+expected)
    test=delta(pre,y)
    assert np.isfinite(yes).all() and np.isfinite(no).all()
    for k,name in enumerate(("P","H")):
        o=y[:,k]
        x=pre[:,k]
        score=test[k]
        threshold=np.quantile(no[:,k],.95)
        yield dict(zone=zone,wave=name,n=len(proj)-3,factor=factors[k],
                   observed2=norm(y)[k],predicted2=norm(pre)[k],delta=score,
                   gain=score/norm(y)[k],fold0=delta(pre[:1],y[:1])[k],
                   fold1=delta(pre[1:],y[1:])[k],slope=(x*o).sum()/(x*x).sum(),
                   cos=(x*o).sum()/np.sqrt((x*x).sum()*(o*o).sum()),
                   pooled=1-np.sum((full[k+1]-expected[k])**2)/np.sum(full[k+1]**2),
                   p0=np.mean(no[:,k]>0),power=np.mean(yes[:,k]>0),null95=threshold,
                   power95=np.mean(yes[:,k]>threshold),
                   tail=(1+np.sum(no[:,k]>=score))/(len(no)+1),
                   lo=np.quantile(delta(bp,by)[:,k],.025),hi=np.quantile(delta(bp,by)[:,k],.975))


def linked(fold,draws,full,removed,ratio,zone,idx,grid):
    # The second prediction uses no flare template.
    proj=project(grid[idx])
    def pair(values):
        return ratio*(values[::-1,...,1,idx]@proj),values[...,2,idx]@proj
    p,y=pair(fold)
    bp,by=pair(draws)
    op,oy=pair(removed)
    expected=ratio*(full[1,idx]@proj)
    held=bp-p[:,None]+expected
    noise=by-y[:,None]
    no=delta(held,noise)
    yes=delta(held,noise+expected)
    leave_out=delta(op,oy)/norm(oy)
    score=delta(p,y)
    return dict(zone=zone,n=len(proj)-3,ratio=ratio,observed2=norm(y),predicted2=norm(p),
                delta=score,gain=score/norm(y),fold0=delta(p[:1],y[:1]),fold1=delta(p[1:],y[1:]),
                slope=(p*y).sum()/norm(p),omit_min=leave_out.min(),omit_max=leave_out.max(),
                false=np.mean(no>0),power=np.mean(yes>0),tail=(1+np.sum(no>=score))/(len(no)+1))


def process(rec,clock,events,rng):
    sec=rec.sector
    t,data,center,mask=load(sec)
    starts=events[events.sector==sec]
    flux,inside,grid,xy,err=read(rec,t,data,mask)
    location=np.max(abs(xy-(data[:,1:3]-center)))
    assert location<1e-5,location
    F,n=flare(t,flux,inside,starts[starts.main].time.values)
    np.testing.assert_allclose(F[inside].sum(),1)
    raw=[flare_fit(t,data,center,start,corrected=False,full=True) for start in starts[starts.main].time]
    accepted=[result for result in raw if result is not None]
    assert n==len(accepted)
    expected=np.average([f[1] for f in accepted],weights=[f[2] for f in accepted],axis=0)
    np.testing.assert_allclose(F[inside]@mask,expected,atol=5e-6)
    axis,prior=coefficients(sec)
    factors=prior[1:]/prior[0]
    checks=[]
    links=[]
    rows=[]
    for window in (60,30):
        per=blocks(t,data,center,clock,starts.time.values,flux,window)
        full,d=images(per.sum(axis=0),inside)
        fit,sampled,depths=[],[],[]
        for group in (per[::2],per[1::2]):
            point,depth=images(group.sum(axis=0),inside)
            w=rng.multinomial(len(group),np.ones(len(group))/len(group),size=N)
            draw,depth_array=images(np.einsum("ni,ijk->njk",w,group),inside)
            fit.append(point)
            sampled.append(draw)
            depths.append(depth_array)
        leave=np.broadcast_to(np.array(fit)[:,None],(2,len(per),*full.shape)).copy()
        for j in (0,1):
            fold=per[j::2]
            leave[j,j::2]=images(fold.sum(axis=0)-fold,inside)[0]
        q=np.stack((F-full[0],*full[1:]))
        actual=q[:,inside]@mask@axis
        if window==60:
            pixels=pd.DataFrame(dict(sector=sec,x=grid[:,0],y=grid[:,1],inside=inside,
                                     F=F,D=full[0],P_diff=full[1],H=full[2],
                                     P_pred=factors[0]*q[0],H_pred=factors[1]*q[0],
                                     D_even=fit[0][0],D_odd=fit[1][0],P_even=fit[0][1],P_odd=fit[1][1],
                                     H_even=fit[0][2],H_odd=fit[1][2]))
        checks.append(dict(sector=sec,window=window,ppm=err,position_error=location,n=len(t),blocks=len(per),flares=n,
                           inside=inside.sum(),outside=(~inside).sum(),C2=float(d),C2_min=np.min(abs(np.array(depths))),
                           sign_change=np.mean(np.sign(depths)!=np.sign(d)),
                           prior_F=prior[0],F=actual[0],prior_P=prior[1],P=actual[1],prior_H=prior[2],H=actual[2]))
        for zone,idx in (("shape",inside),("outer",~inside)):
            for row in compare(np.stack(fit),np.stack(sampled),full,F,factors,zone,idx,grid):
                rows.append(dict(sector=sec,window=window,**row))
            orbit=linked(np.stack(fit),np.stack(sampled),full,leave,factors[1]/factors[0],zone,idx,grid)
            links.append(dict(sector=sec,window=window,reserved=sec in (20,60,73),**orbit))
    return rows,checks,pixels,links


def run():
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    events=pd.concat([pd.read_csv(ROOT.parent/"flares"/(p+"events.csv")) for p in ("","later_")])
    scores,checks,images_out,links=[],[],[],[]
    for rec in pd.read_csv(MANIFEST).itertuples():
        rng=np.random.default_rng([202612,rec.sector])
        s,c,p,orbit=process(rec,clock,events,rng)
        links.extend(orbit)
        scores.extend(s)
        checks.extend(c)
        images_out.append(p)
    table=pd.DataFrame(scores)
    pd.DataFrame(links).to_csv("linked.csv",index=False,float_format="%.9g")
    print(pd.DataFrame(checks).to_string(index=False))
    print(table[table.window==60].to_string(index=False))
    print(table.groupby(["window","zone","wave"])[["observed2","delta"]].sum())
    pd.DataFrame(checks).to_csv("checks.csv",index=False,float_format="%.9g")
    table.to_csv("scores.csv",index=False,float_format="%.9g")
    pd.concat(images_out).to_csv("shapes.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    run()
