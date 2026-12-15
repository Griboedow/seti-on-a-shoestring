"""Search-family and scanning-law stress tests motivated by C48. Diagnostic only."""
from orbit import *


def grid(z):
    span=np.ptp(z.t)
    f=np.linspace(1/800,1/20,int(np.ceil(8*span*(1/20-1/800)))+1)
    p=1/f
    p=p[(p<320)|(p>410)]
    q=projection(z.x)
    phi=np.array([residual(q,harmonic(z.t,z.x,x)) for x in p])
    u,s,_=np.linalg.svd(phi,full_matrices=False)
    ok=s[:,0]<=s[:,-1]*100
    return p[ok],u[ok].transpose(0,2,1).copy(),q


def wild(z,name,draws=19999):
    p,U,q=grid(z)
    r=residual(q,z.y)
    obs=np.sum((U@r)**2,axis=1)/(r@r)
    peak=int(np.argmax(obs))
    # Sign-flip daily groups, with approximate HC2 leverage adjustment.
    # This alternative null keeps the scan sequence and residual amplitudes.
    data=r/np.sqrt(1-np.sum(q*q,axis=1))
    rng=np.random.default_rng(20261216)
    n=0
    for start in range(0,draws,256):
        count=min(256,draws-start)
        g=rng.choice(np.array([-1.,1.]),size=(int(z.g.max()+1),count))
        y=residual(q,data[:,None]*g[z.g])
        resp=(U.reshape((-1,len(r)))@y).reshape((len(p),4,count))
        maxima=np.max(np.sum(resp**2,axis=1),axis=0)/np.sum(y*y,axis=0)
        n+=int(np.sum(maxima>=obs[peak]))
    idx=np.argmin(abs(p-P48))
    save("periods_"+name+".csv",[dict(period=P,fraction=f) for P,f in zip(p,obs)])
    return dict(model=name,n=len(r),parameters=q.shape[1],best_period=p[peak],gain=obs[peak],
                near_forecast=p[idx],forecast_gain=obs[idx],draws=draws,exceedances=n,p_max=(n+1)/(draws+1))


def blocked(z,name):
    rows=[]
    # Training and validation have disjoint contiguous time ranges.
    for portion in (.5,.60,.70):
        split=int((z.g.max()+1)*portion)
        for reverse in [False,True]:
            train=z.g<split
            if reverse:
                train=~train
            val=~train
            if min(train.sum(),val.sum())<z.x.shape[1]+6:
                continue
            sub=replace(z,t=z.t[train],x=z.x[train],y=z.y[train])
            periods,U,q=grid(sub)
            y=residual(q,sub.y)
            p=periods[np.argmax(np.sum((U@y)**2,axis=1))]
            d=residual(q,harmonic(sub.t,sub.x,p))
            b=np.linalg.lstsq(d,y,rcond=None)[0]
            Q=projection(z.x[val])
            r=residual(Q,z.y[val])
            sig=residual(Q,harmonic(z.t[val],z.x[val],p)@b)
            rows.append(dict(model=name,early_fraction=portion,train_late=int(reverse),
                             n_train=train.sum(),n_test=val.sum(),best=p,scale=(r@sig)/(sig@sig),
                             rss0=r@r,rss=np.sum((r-sig)**2)))
    return rows


def angular_alias(z):
    # Compare explicitly with a simple combination of Gaia's mean precession rate
    # (5.8 cycles per year) and the annual rate. This is not a full scanning-law model.
    alias_period=365.25/(5.8-3)
    p0=solve(z)["p"]
    baseline=fit(z,p0)
    sec=fit(z,alias_period)
    design=harmonic(z.t,z.x,p0)
    b=np.array([baseline[k] for k in ("ec","nc","es","ns")])
    ph=residual(projection(z.x),design@b)
    zex=augmented(curve(C48,True),"extended")
    exp=residual(projection(zex.x),ph)
    return dict(period=p0,rss=baseline["rss"],alias_period=alias_period,rss_alias=sec["rss"],
                cycles_slip=np.ptp(z.t)*abs(1/p0-1/alias_period),power_removed_extra=1-exp@exp/(ph@ph))


def photometry(z):
    with np.load(path(C48,PHOT)) as a:
        ids={k:j for j,k in enumerate(a["transit_id"])}
        idx=np.array([ids[k] for k in z.tid])
        flux=a["g_flux"][idx]
        err=a["g_flux_error"][idx]
        good=(a["g_n_obs"][idx]>=5)&(err>0)&(err<100)&np.isfinite(flux)
    light=(flux-np.median(flux[good]))/np.median(flux[good])
    a=np.arctan2(z.x[:,0],z.x[:,1])
    phi=TAU*z.t/P48
    raw=residual(projection(z.x),z.y)
    out=[]
    for degree in (0,3,7,9):
        x=np.column_stack([np.ones(len(a))]+[fun(n*a) for n in range(2,degree+1) for fun in (np.sin,np.cos)])
        q=projection(x[good])
        d=residual(q,np.c_[np.sin(phi),np.cos(phi)][good])
        r=residual(q,light[good])
        b=np.linalg.lstsq(d,r,rcond=None)[0]
        out.append(dict(harmonics_to=degree,n=len(r),period=P48,frac_amplitude=np.linalg.norm(b),
                  variance_gain=(d@b)@(d@b)/(r@r),correlation_al=np.corrcoef(raw[good],light[good])[0,1]))
    return out


if __name__=="__main__":
    z=augmented(curve(C48,True),"colour")
    save("alias.csv",[angular_alias(z)])
    save("photometry.csv",photometry(z))
    out,tests=[],[]
    for name,c in [("original",curve(C48)),("colour",z),("extended",augmented(curve(C48,True),"extended"))]:
        out.extend(blocked(c,name))
        tests.append(wild(c,name))
        print(tests[-1],flush=True)
        save("block_checks.csv",out)
        save("sign_tests.csv",tests)
