"""Descriptive orbital cross-checks, with no change to the original sample, split or flags."""
from dataclasses import replace
from scipy.optimize import minimize_scalar,least_squares
from scipy.stats import chi2
from hd import *
from cadence import C48,COLOR,PHOT

P48=129.7676457693994
TAU=2*np.pi


def orbital(t,x,period,e=0.,t0=0.):
    if e==0.:
        return harmonic(t,x,period)
    M=TAU*(t-t0)/period
    E=M.copy()
    for _ in range(13):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.hstack((x[:,:2]*(np.cos(E)-e)[:,None],x[:,:2]*(np.sqrt(1-e*e)*np.sin(E))[:,None]))


def axes(b):
    B=b.reshape(2,2)
    a=np.linalg.svd(B,compute_uv=False)
    ci=np.linalg.det(B)/a[0]**2
    return a[0],abs(ci),np.rad2deg(np.arccos(np.clip(-ci,-1.,1.)))


def fit(z,P=P48,e=0.,t0=0.,sel=None):
    k=np.ones(len(z.t),bool) if sel is None else sel
    x,y,t=z.x[k],z.y[k],z.t[k]
    q=projection(x)
    r=residual(q,y)
    design=orbital(t,x,P,e,t0)
    d=residual(q,design)
    b=np.linalg.lstsq(d,r,rcond=None)[0]
    a,ci,inc=axes(b)
    err=r-d@b
    base=np.linalg.lstsq(x,y-design@b,rcond=None)[0]
    return dict(n=len(t),p=P,e=e,t0=t0,amplitude=a,abs_cos_i=ci,inclination=inc,
                parallax=base[4],rss0=r@r,rss=err@err,fraction=1-(err@err)/(r@r),
                condition=np.linalg.cond(d),nominal_k=TAU*KMS*365.25/P*a/base[4]*np.sqrt((1-ci**2)/(1-e**2)),
                ec=b[0],nc=b[1],es=b[2],ns=b[3])


def solve(z,P=P48,sel=None,ecc=False):
    k=np.ones(len(z.t),bool) if sel is None else sel
    x,y,t=z.x[k],z.y[k],z.t[k]
    q=projection(x)
    r=residual(q,y)
    def err(a):
        d=residual(q,orbital(t,x,*a))
        return r-d@np.linalg.lstsq(d,r,rcond=None)[0]
    end=500 if P>190 else 360
    w=P**2/np.ptp(z.t)*.60
    low,high=P-w,P+w
    obj=lambda p:np.sum(err([p])**2)
    best=minimize_scalar(obj,bounds=(low,high),method="bounded")
    if not ecc:
        return fit(z,best.x,sel=k)
    guess=[least_squares(err,[best.x,.12,f*P],bounds=([low,0.,-P],[high,.85,P]),max_nfev=end)
           for f in [-.5,-.25,0,.25,.5]]
    p,e,t0=min(guess,key=lambda m:m.cost).x
    return fit(z,p,e,t0,sel=k)


def augmented(z,mode):
    if mode=="5p":
        return replace(z,x=z.x[:,:5])
    if mode=="7p":
        return z
    with np.load(path(C48,COLOR)) as a:
        ii=np.array([list(a["transit_id"]).index(ti) for ti in z.tid])
        col=np.nanmedian(a["colour_factor_al"][ii,1:],axis=1)
        rate=a["ac_rate"][ii]
        zz=a["zeta"][ii]
        fov=((z.tid>>15)&3)
        row=(z.tid>>12)&7
    if mode=="colour":
        return replace(z,x=np.c_[z.x,col])
    phi=np.arctan2(z.x[:,0],z.x[:,1])
    extras=np.column_stack([tr(n*phi) for n in [2,4,5,6,7,8,9] for tr in (np.sin,np.cos)])
    if mode=="harmonics":
        return replace(z,x=np.c_[z.x,col,extras])
    assert mode=="extended"
    return replace(z,x=np.c_[z.x,col,extras,rate,zz,rate**2,rate*zz,fov,row])


def recovery_masks():
    out=[]
    for item in load("epoch_inputs.csv"):
        if item["product"]!="EPOCH_ASTROMETRY" or not int(item["visits"]):
            continue
        sid=item["source_id"]
        z=curve(sid,True)
        result=Search(z).evaluate(z.y,np.random.default_rng(int(sid)))
        out.append(dict(code=item["code"],source_id=sid,**result))
    save("agis.csv",out)


def first_pass():
    table=load("solutions.csv")
    direct=[]
    veloc=[]
    for r in table:
        if r["table"]!="two_body_orbit" or r["solution_type"]!="Orbital" or not path(r["source_id"]).exists():
            continue
        sid=r["source_id"]
        p=np.array([num(r,k) for k in PARAMS])
        for agis,mean in [(False,False),(True,False),(True,True)]:
            z=curve(sid,agis,mean)
            direct.append(dict(code=r["code"],agis=int(agis),mean=int(mean),**al(z,p)))
        if not path(sid,"RV").exists():
            continue
        t,y,s=rv(sid)
        K0=elements(p,np.zeros(1))[2].item()
        d=dict(code=r["code"],n_valid=len(t),K_photocentre=K0)
        if len(y):
            K,h,kfit,kerr,null,chi=profile(t,y,s,p)
            d.update(K_fit=kfit,K_sigma=kerr,chi2_constant=null,chi2_fixed_best_sign=chi)
        veloc.append(d)
    save("direct_check.csv",direct)
    save("velocities.csv",veloc)


def local(z):
    all_stars=[]
    stacks=[]
    for row in load("local_stars.csv"):
        sid=row["source_id"]
        if not path(sid).exists():
            continue
        c=curve(sid,True)
        if len(c.y)<20:
            continue
        r=residual(projection(c.x),c.y)
        match=(abs(z.t[:,None]-c.t[None,:])<60/86400.)&((((z.tid[:,None]^c.tid[None,:])>>15)&3)==0)
        use=match.sum(axis=1)==1
        series=np.full(len(z.y),np.nan)
        series[use]=r[match[use].argmax(axis=1)]
        stacks.append(series)
        f=fit(c)
        s=Search(c)
        if s.ok:
            pp=s.best(c.y)[0]
        else:
            pp=np.nan
        all_stars.append(dict(code=row["code"],matches=use.sum(),search_period=pp,**f))
    save("local_results.csv",all_stars)
    stacks=np.array(stacks)
    n=np.sum(np.isfinite(stacks),axis=0)
    med=np.zeros(len(n))
    mask=n>=4
    med[mask]=np.nanmedian(stacks[:,mask],axis=0)
    save("common.csv",[dict(tcb_minus_ref=t,n_nearby=k,median=v) for t,k,v in zip(z.t,n,med)])
    return replace(z,y=z.y-med)


def robust():
    report=[]
    for agis,mean in [(False,False),(False,True),(True,False),(True,True)]:
        z=curve(C48,agis,mean)
        for mode in ("5p","7p","colour","harmonics","extended"):
            c=augmented(z,mode)
            report.append(dict(agis=int(agis),mean=int(mean),mode=mode,**solve(c)))
            if agis and mode in ("colour","7p"):
                report.append(dict(agis=1,mean=int(mean),mode=mode+"_eccentric",**solve(c,ecc=True)))
        if agis and not mean:
            report.append(dict(agis=1,mean=0,mode="nearby_subtraction",**solve(local(z))))
    save("c48_fits.csv",report)
    shifts=[]
    for sid,code in [(C48,"C48"),("1813144053445574784","C23")]:
        for agis,mean in [(False,False),(True,False),(True,True)]:
            z=curve(sid,agis,mean)
            for fold in [0,1,2]:
                c=replace(z,g=z.g+2-fold)
                res=Search(c).evaluate(c.y,np.random.default_rng(int(sid)))
                shifts.append(dict(code=code,agis=int(agis),mean=int(mean),fold=fold,**res))
    save("refolds.csv",shifts)


def bootstrap():
    z=augmented(curve(C48,True),"colour")
    rng=np.random.default_rng(20261216)
    draws=[]
    groups=[np.flatnonzero(z.g==i) for i in np.unique(z.g)]
    for i in range(2000):
        k=np.concatenate([groups[g] for g in rng.integers(len(groups),size=len(groups))])
        draws.append(solve(z,sel=k))
    df=pd.DataFrame(draws)
    f=(df.amplitude/df.parallax)**3/(df.p/365.25)**2
    m1=rng.uniform(.72,.90,size=len(f))
    df["mass_dark"]=[brentq(lambda m:m**3/(m+mass)**2-ff,0,20) for ff,mass in zip(f,m1)]
    df["amrf"]=(f/m1)**(1/3)
    df[["p","amplitude","abs_cos_i","inclination","parallax","nominal_k","mass_dark","amrf"]].quantile(
        [.025,.16,.50,.84,.975]).to_csv(ROOT/"c48_interval.csv",index_label="quantile")
    leave=[]
    for i in range(len(groups)):
        leave.append(solve(z,sel=z.g!=i))
    save("c48_delete_group.csv",leave)


def trends():
    out=[]
    for name in ("C43","C36","C23","C48"):
        sid=next(s["source_id"] for s in load("stellar.csv") if s["code"]==name)
        for agis in (False,True):
            z=curve(sid,agis)
            t=z.t/365.25
            D=np.c_[z.x[:,:2]*(.5*t**2)[:,None],z.x[:,:2]*(t**3/6.)[:,None]]
            test=z.g%3==2
            for degree in (2,3):
                d=D[:,:2*(degree-1)]
                def fits(k):
                    q=projection(z.x[k])
                    x=residual(q,d[k])
                    r=residual(q,z.y[k])
                    return x,r,np.linalg.lstsq(x,r,rcond=None)[0]
                x,r,b=fits(np.ones(len(t),bool))
                pred=fits(~test)[2]
                v,rv,_=fits(test)
                out.append(dict(code=name,agis=int(agis),degree=degree,n=len(t),a_ra=b[0],a_dec=b[1],
                                j_ra=b[2] if degree==3 else "",j_dec=b[3] if degree==3 else "",
                                rss0=r@r,rss=np.sum((r-x@b)**2),valid_rss0=rv@rv,
                                valid_rss=np.sum((rv-v@pred)**2)))
    save("trends.csv",out)


if __name__=="__main__":
    first_pass()
    recovery_masks()
    robust()
    trends()
    bootstrap()
