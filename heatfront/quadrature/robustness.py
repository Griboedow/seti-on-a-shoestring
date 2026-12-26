"""Sensitivity of two-temperature examples to calibration and the mean spectrum."""
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd

from measure import HERE,PROJECT,load,path,extended,solve
from positions import fit
from controls import orbit
from coverage import V,SINI,WD
from spectral import angular,measure,delta,xp_inputs
from retrieve import CACHE,atmos,read_xp
from colours import phot

N=2048


def samples():
    rng=np.random.default_rng(6256103)
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    projected=orbit(clock)
    flares=HERE.parent/"flares"
    moments=pd.concat([pd.read_csv(flares/(p+"axes.csv")) for p in ("","later_")])
    events=pd.concat([pd.read_csv(flares/(p+"events.csv")) for p in ("","later_")])
    all_obs=[]
    omissions=[]
    for j,sec in enumerate((19,20,59,60,73)):
        t,data,center,_=load(sec)
        crowd=fits.getheader(path(sec),1)["CROWDSAP"]
        J=WCS(fits.getheader(path(sec),2),naxis=2).celestial.pixel_scale_matrix*3.6e6
        shift=projected@np.linalg.inv(J).T*crowd
        ref=moments.query('sector==@sec and signal=="pooled"').iloc[0]
        axis=np.array([ref.axis_col,ref.axis_row])
        starts=events[events.sector==sec]
        blocks=extended(t,data,center,clock,starts.time.values,True,2)
        w=rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=N)
        b=solve(blocks.sum(axis=0))
        beta=solve(np.einsum("ni,ijk->njk",w,blocks))
        points=[]
        for start in starts[starts.main].time:
            res=fit(t,data,center,start,full=True)
            if res is not None:
                points.append([start,res[1]@axis,res[2]])
        pts=np.array(points)
        def frame(y,excess):
            # Two measurements (brightness, moment) at two phases.
            second=y[...,2,1:]@axis/y[...,2,0]
            f=y[...,:2,0]
            m=(y[...,:2,1:]-shift)@axis-f*second[...,None]
            ratio=excess-second
            assert np.min(ratio)>.01
            return np.stack((f,m/ratio[...,None]),axis=-2)/(crowd*(1-WD))
        absolute=np.average(pts[:,1],weights=pts[:,2])
        np.testing.assert_allclose(absolute-b[2,1:]@axis/b[2,0],axis@[ref.col,ref.row],atol=1e-7)
        all_obs.append(frame(np.concatenate([b[None],beta]),absolute))
        if len(pts)>1:
            for i,start in enumerate(pts[:,0]):
                other=np.delete(pts,i,axis=0)
                offset=np.average(other[:,1],weights=other[:,2])
                omissions.append((j,sec,start,frame(b,offset)))
    data=np.stack(all_obs,axis=1)
    missing=[]
    labels=[]
    for j,sec,start,values in omissions:
        absent=data[0].copy()
        absent[j]=values
        missing.append(absent)
        labels.append(dict(sector=sec,start=start))
    return np.concatenate([data,missing]),labels


def color(m,base,wave):
    return np.stack((m[...,0],(base*m[...,0]-m[...,1])/(base-wave)),axis=-1)


def covers(u):
    return np.linalg.norm(u,axis=-1).max(axis=-2)


def solve_maps(fl,obs):
    grid=pd.read_csv("basis.csv").query("atmosphere=='PHOENIX'").set_index("temperature")
    hot=grid.loc[3200,f"hot{fl}"]
    base=grid.loc[3200,"moment"]
    disk=grid.loc[[3200,2600,3000,6674]]
    eta=1-disk.flux.values[1:3]
    dip=disk[["dip_flux","dip_moment"]].values
    K=color(dip[0]-dip[1:3],base,hot).T
    rate=color(disk[["velocity","velocity_moment"]].values,base,hot)
    y=obs.copy()
    y[:,:,:,1]+=V*WD/(1-WD)*(.27/.804)*rate[-1]
    def infer(a):
        frac=np.column_stack((1-a.sum(axis=1),a))
        vel=V*frac@rate[:3]
        residual=-y*(1-a@eta)[:,None,None,None]
        residual[:,:,:,1]+=vel[:,None,:]
        return np.linalg.inv(K)@residual
    a=np.full((len(obs),2),.12)
    for _ in range(80):
        a=covers(infer(a))
        if np.max(abs(a-covers(infer(a))))<1e-10:
            break
    u=infer(a)
    err=np.max(abs(covers(u)-a),axis=1)
    peak=a.sum(axis=1)+np.linalg.norm(u.sum(axis=2),axis=-1).max(axis=1)
    good=(err<1e-8)&(peak<=1)&(a@eta<1)
    ref=pd.read_csv("coverage.csv").query(
        'atmosphere=="PHOENIX" and populations==2 and reference_shift_nm==0 and flare==@fl').iloc[0]
    assert ref.outer-1e-7<=a[0].sum()<=ref.inner+1e-7
    return pd.DataFrame(dict(flare=fl,cover2600=a[:,0],cover3000=a[:,1],
                             total=a.sum(axis=1),peak=peak,error=err,valid=good))


def grids():
    # Integrate linear spectra within 2 nm bins centered on the Gaia grid.
    center=np.arange(336.,1199.,2.)
    disk=[]
    projection=[]
    for t in (3200,2600,3000):
        with fits.open(CACHE/atmos(t),memmap=False) as ff:
            a=ff[0]
            h=a.header
            x=(h["CRVAL1"]+np.arange(h["NAXIS1"])*h["CDELT1"])/10
            mu=ff[1].data.astype(float)
            idx=np.searchsorted(x,center-1)[:,None]+np.arange(21)
            np.testing.assert_allclose(x[idx],center[:,None]+np.linspace(-1,1,21))
            intens=np.trapezoid(a.data[:,idx].astype(float),x[idx][None],axis=2)/2
            disk.append(angular(intens,mu))
            projection.append(SINI*angular(intens,mu,2))
    return center,np.stack(disk),np.stack(projection)


def empirical(obs):
    x,disk,proj=grids()
    response=np.loadtxt(CACHE/"tess.csv",delimiter=",",skiprows=7).T
    xp=read_xp((CACHE/"xpdr3.zip").read_bytes())
    # Integrate on a finer grid to account for the response and Doppler derivative.
    w=np.arange(336,1198,.025)
    def count(f,D=1.):
        return measure(f,w,response,D)
    def fill(f):
        return np.interp(w,x,f)
    wd=phot(w,6674)/w
    wd/=count(wd)[0]
    rows=[]
    for name,M in xp_inputs(xp,w,response):
        M/=count(M)[0]
        assert M.min()>0
        speed=delta(count,V,M)+(WD/(1-WD))*delta(count,-V*.27/.804,wd)
        for fl in (8000,12000):
            hot=count(phot(w,fl)/w)
            wave=hot[1]/hot[0]
            def infer(a):
                mean=fill(np.r_[1-a.sum(),a]@disk)
                multiplier=M/mean
                base=count(multiplier*fill(disk[0]))
                ref=base[1]/base[0]
                K=np.stack([count(multiplier*fill(proj[0]-f)) for f in proj[1:]])
                matrix=color(K,ref,wave).T
                rate=color(speed,ref,wave)
                corr=-obs.copy()
                corr[:,:,1]+=rate
                u=np.linalg.inv(matrix)@corr
                np.testing.assert_allclose(matrix@u,corr,atol=1e-10)
                return u,ref
            a=np.array([.1,.15])
            for _ in range(80):
                trial=covers(infer(a)[0])
                if trial.sum()>1:
                    break
                a=trial
                if np.max(abs(a-covers(infer(a)[0])))<1e-10:
                    break
            u,ref=infer(a)
            residual=np.max(abs(a-covers(u)))
            peak=a.sum()+np.linalg.norm(u.sum(axis=1),axis=1).max()
            rows.append(dict(input=name,flare=fl,cover2600=a[0],cover3000=a[1],
                             total=a.sum(),peak=peak,base_nm=ref,mean_nm=count(M)[1],
                             beam_ppm=speed[0]*(1-WD)*1e6,error=residual,
                             feasible=(residual<1e-8 and peak<=1)))
    return pd.DataFrame(rows)


def run():
    data,dropped=samples()
    summary=[]
    omitted=[]
    for fl in (8000,12000):
        d=solve_maps(fl,data)
        sims=d.iloc[1:1+N]
        good=sims[sims.valid]
        summary.append(dict(flare=fl,central=d.iloc[0].total,trials=N,
                            converged=(sims.error<1e-8).sum(),physical=len(good),
                            below_half=(good.total<.5).sum(),
                            lo=good.total.quantile(.025),median=good.total.median(),
                            hi=good.total.quantile(.975),maximum=good.total.max()))
        omit=d.iloc[1+N:].reset_index(drop=True)
        omitted.append(pd.concat((pd.DataFrame(dropped),omit),axis=1))
    out=pd.DataFrame(summary)
    skip=pd.concat(omitted)
    check=empirical(data[0])
    print(out.to_string(index=False))
    print(skip.groupby("flare").total.agg(["min","max"]))
    print(check.to_string(index=False))
    out.to_csv("boot.csv",index=False,float_format="%.9g")
    skip.to_csv("delete.csv",index=False,float_format="%.13g")
    check.to_csv("empirical.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    run()
