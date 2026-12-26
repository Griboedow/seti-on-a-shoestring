"""Bracket common cool-region coverage under disk-integrated intensity laws."""
import sys

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from mixture import V,WD,SINI,phot

TEMP=[2600,2800,3000]


def blackbody():
    w=np.linspace(600,1000,8001)
    def moments(t):
        f=phot(w,t)
        return np.array([np.trapezoid(f,w),np.trapezoid(f*w,w)])
    def boost(t):
        h=1e-5
        return (moments(t*(1+h))-moments(t*(1-h)))/(2*h)
    temp=[3220,*TEMP,6674]
    disk=np.array([moments(t) for t in temp])
    vel=np.array([boost(t) for t in temp])
    return fit_inputs(temp[0],disk,2/3*SINI*disk[:-1],vel,{t:moments(t) for t in (8000,12000)})


def model(response):
    from astropy.io import fits
    from retrieve import CACHE,atmos
    from spectral import measure,delta
    mean,proj,boost=[],[],[]
    for t in [3200,*TEMP]:
        with fits.open(CACHE/atmos(t),memmap=False) as ff:
            a=ff[0]
            hdr=a.header
            assert hdr["PHXTEFF"]==t and hdr["PHXLOGG"]==5. and hdr["CUNIT1"]=="Angstrom"
            x=(hdr["CRVAL1"]+np.arange(hdr["NAXIS1"])*hdr["CDELT1"])/10
            mu=ff[1].data.astype(float)
            keep=(x>300)&(x<1200)
            w=x[keep]
            spectrum=a.data[:,keep].astype(float)
            count=lambda f,D=1.:measure(f,w,response,D)
            projected=spectrum*mu[:,None]
            disk=np.trapezoid(projected,mu,axis=0)
            dipole=np.trapezoid(projected*mu[:,None],mu,axis=0)
            mean.append(count(disk))
            proj.append(SINI*count(dipole))
            boost.append(delta(count,V,disk)/V)
    mean.append(count(phot(w,6674)/w))
    boost.append(delta(count,V,phot(w,6674)/w)/V)
    return fit_inputs(3200,np.array(mean),np.array(proj),np.array(boost),
                      {t:count(phot(w,t)/w) for t in (8000,12000)})


def fit_inputs(t,disk,dipole,boost,flares):
    # Normalize all cool-star columns to the count from the unspotted sphere.
    norm=disk[:,0].copy()
    norm[1:-1]=norm[0]
    return (t,disk/norm[:,None],dipole/norm[0],boost/norm[:,None],
            {fl:m[1]/m[0] for fl,m in flares.items()})


def equations(grid,temps,fl,shift):
    t,mean,dip,boost,waves=grid
    ref=mean[0,1]+shift
    def response(x):
        return np.stack((x[...,0],(ref*x[...,0]-x[...,1])/(ref-waves[fl])),axis=-1)
    k=len(temps)
    idx=[TEMP.index(v)+1 for v in temps]
    deficit=response(dip[0]-dip[idx])
    eta=1-mean[idx,0]
    speed=response(boost)
    obs=pd.read_csv("quadratures.csv").query('case=="main" and channel=="along"')
    ast=pd.read_csv("astrometry.csv").query('channel=="along"').set_index("sector")
    n=k*(1+2*len(obs))
    eq=np.zeros((len(obs)*4,n))
    target=[]
    for j,r in enumerate(obs.itertuples()):
        a=ast.loc[r.sector]
        proj=np.array([[r.C,r.S],
                       [r.C*a.p_relative,(r.S-r.B)*a.p_relative+r.B*a.q_relative]])
        proj/=r.B/.003106*(1-WD)
        # Move the counter-rotating white dwarf contribution to the data.
        proj[:,1]+=V*WD/(1-WD)*(.27/.804)*speed[-1]
        for m in range(2):
            rows=slice(j*4+m*2,j*4+m*2+2)
            offset=k*(1+2*j+m)
            eq[rows,offset:offset+k]=deficit.T
            eq[rows,:k]=-np.outer(proj[:,m],eta)-m*V*(speed[idx]-speed[0]).T
            target.extend(-proj[:,m]+m*V*speed[0])
    return eq,np.array(target),obs.sector.values


def inequalities(k,visits,n,bound):
    v=np.arange(n)*2*np.pi/n
    normal=np.column_stack((np.cos(v),np.sin(v)))
    c=np.cos(np.pi/n) if bound=="inner" else 1.
    # For inner polygons any vector satisfying all rows has norm <= its
    # allowed coverage, including halfway between adjacent normals.
    face=np.zeros(((k+1)*visits,n,k*(1+2*visits)))
    rhs=np.zeros((len(face),n))
    for j in range(visits):
        i=(k+1)*j
        offset=k*(1+2*j)
        for h in range(k):
            face[i+h,:,h]=-c
            face[i+h,:,offset+h]=normal[:,0]
            face[i+h,:,offset+h+k]=normal[:,1]
        face[i+k,:,:k]=c
        face[i+k,:,offset:offset+k]=normal[:,:1]
        face[i+k,:,offset+k:offset+2*k]=normal[:,1:]
        rhs[i+k]=c
    return face.reshape(-1,face.shape[-1]),rhs.ravel()


def optimize(grid,temps,flare,shift,n):
    t=grid[0]
    eq,out,sectors=equations(grid,temps,flare,shift)
    k=len(temps)
    visits=len(sectors)
    record=dict(populations=k,
                flare=flare,reference_shift_nm=shift,sides=n)
    examples=[]
    for bound in ("outer","inner"):
        lhs,rhs=inequalities(k,visits,n,bound)
        fit=linprog(np.r_[np.ones(k),np.zeros(k*2*visits)],A_ub=lhs,b_ub=rhs,A_eq=eq,b_eq=out,
                    bounds=[(0,1)]*k+[(None,None)]*(k*2*visits),method="highs-ds",
                    options=dict(primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        if not fit.success:
            assert fit.status==2
            record[bound]=np.nan
            continue
        record[bound]=fit.fun
        if bound!="inner":
            continue
        a=fit.x[:k]
        u=fit.x[k:].reshape(visits,2,k)
        max_cover=np.max(np.linalg.norm(u.sum(axis=2),axis=1))+a.sum()
        assert np.all(np.linalg.norm(u,axis=1)<=a+1e-7) and max_cover<=1+1e-7
        np.testing.assert_allclose(eq@fit.x,out,atol=1e-8)
        teff=((1-a.sum())*float(t)**4+a@(np.array(temps,float)**4))**.25
        record.update(max_cover=max_cover,T_eff=teff,radius_equiv=.29*(3220/teff)**2)
        for j,sec in enumerate(sectors):
            for i,temp in enumerate(temps):
                examples.append(dict(populations=k,flare=flare,
                                     reference_shift_nm=shift,sector=sec,temperature=temp,cover=a[i],
                                     cosine=u[j,0,i],sine=u[j,1,i]))
    if np.isfinite(record["inner"]):
        assert record["outer"]<=record["inner"]+1e-9
    return record,examples


def coefficients(name,grid):
    t,mean,dip,speed,wave=grid
    for i,temperature in enumerate([t,*TEMP,6674]):
        d=dip[i] if i<len(dip) else [np.nan,np.nan]
        yield dict(atmosphere=name,temperature=temperature,flux=mean[i,0],moment=mean[i,1],
                   dip_flux=d[0],dip_moment=d[1],velocity=speed[i,0],velocity_moment=speed[i,1],
                   hot8000=wave[8000],hot12000=wave[12000])


def run(phoenix,svo):
    grids={"Planck":blackbody()}
    if phoenix:
        from retrieve import CACHE
        grids["PHOENIX"]=model(np.loadtxt(CACHE/"tess.csv",delimiter=",",skiprows=7).T)
    if svo:
        from alternate import response
        for name,f in response().items():
            grids["SVO_"+name]=model(f)
    table=[]
    rows=[]
    basis=[]
    for name,grid in grids.items():
        basis.extend(coefficients(name,grid))
        for temps in ([2600,3000],TEMP):
            for delta in (0,-5,5):
                for flare in (8000,12000):
                    coarse,_=optimize(grid,temps,flare,delta,64)
                    bounds,sol=optimize(grid,temps,flare,delta,256)
                    for key,sign in (("outer",1),("inner",-1)):
                        if np.isfinite(coarse[key]) and np.isfinite(bounds[key]):
                            assert sign*(bounds[key]-coarse[key])>=-1e-8
                    table.append(dict(atmosphere=name,**bounds))
                    rows.extend(dict(atmosphere=name,**row) for row in sol)
    d=pd.DataFrame(table)
    print(d.to_string(index=False))
    prior=pd.read_csv("common.csv").query("mode=='spotted'").groupby("flare").mean(numeric_only=True)
    for result in d.query("atmosphere=='Planck' and reference_shift_nm==0 and populations==2").itertuples():
        val=prior.loc[result.flare].mean_cover
        assert result.outer-1e-8<=val<=result.inner+1e-8
    pd.DataFrame(basis).to_csv("basis.csv",index=False,float_format="%.13g")
    d.to_csv("coverage.csv",index=False,float_format="%.10g")
    pd.DataFrame(rows).to_csv("maps.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    run("--phoenix" in sys.argv,"--svo" in sys.argv)
