"""Check the nominal DR4 orbit of HD 202410 A against multi-epoch Gaia velocities and positions."""
from epochs import *
from scipy.optimize import brentq
from scipy.stats import chi2

KMS=4.74047046
PARAMS="ra dec parallax pmra pmdec semi_major_axis arg_periastron pos_ascending_node inclination eccentricity period t_periastron".split()


def data():
    m=id_query("gaiadr4.nss_masses",[A],"m1,m1_lower,m1_upper,m2,m2_lower,m2_upper,combination_method")[0]
    row=id_query("gaiadr4.nss_two_body_orbit",[A],"*")[0]
    assert row["solution_type"]=="Orbital" and row["bit_index"]=="8191"
    values=np.array([num(row,k) for k in PARAMS])
    errors=np.array([num(row,k+"_error") for k in PARAMS])
    raw=np.fromstring(row["correlations"].strip("()[]"),sep=",")
    corr=np.eye(len(values))
    ij=np.tril_indices(len(values),-1)
    corr[ij]=raw
    corr[(ij[1],ij[0])]=raw
    cov=corr*errors[:,None]*errors
    assert np.min(np.linalg.eigvalsh(corr))>0.
    return values,errors,cov,m


def elements(p,t):
    """Eccentric anomaly and two orbital-plane coordinates at the barycentric times."""
    plx,a,w,node,inc,e,per,t0=(np.asarray(p)[...,j,None] for j in [2,5,6,7,8,9,10,11])
    w,node,inc=np.deg2rad([w,node,inc])
    M=(t-t0)*2*np.pi/per
    E=M.copy()
    for _ in range(12):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x=np.cos(E)-e
    y=np.sqrt(1-e*e)*np.sin(E)
    c=np.cos(w)*x-np.sin(w)*y
    s=np.sin(w)*x+np.cos(w)*y
    # Position angle is measured east of north. A simultaneous node and periastron
    # flip by pi leaves the photocentre unchanged and reverses the radial velocity.
    east=a*(np.sin(node)*c+np.cos(node)*np.cos(inc)*s)
    north=a*(np.cos(node)*c-np.sin(node)*np.cos(inc)*s)
    K=2*np.pi*(a/plx)*KMS*365.25/per*np.sin(inc)/np.sqrt(1-e*e)
    unit=c/(1-e*np.cos(E))+e*np.cos(w)
    return east,north,K,unit


def rv(sid=A):
    with np.load(path(sid,"RV")) as z:
        ok=(z["rv_validity_flag"]==1)&(z["radial_velocity_error"]>0)&np.isfinite(z["radial_velocity"])
        return z["obs_time_rv"][ok]-REF,z["radial_velocity"][ok],z["radial_velocity_error"][ok]


def profile(t,y,s,p):
    _,_,K,unit=elements(p,t)
    w=1/(s*s)
    center=lambda v:v-((w*v).sum(axis=-1,keepdims=True)/w.sum())
    R,D=center(y),center(unit)
    kerr=((D*D*w).sum(axis=-1))**-.5
    kfit=(R*D*w).sum(axis=-1)*kerr**2
    chi0=float((w*R**2).sum())
    K=K[...,0]
    chinom=chi0+((K-abs(kfit))/kerr)**2-(kfit/kerr)**2
    return K,unit,kfit,kerr,chi0,chinom


def al(c,p,nuisance=5):
    q=projection(c.x[:,:nuisance])
    r=residual(q,c.y)
    e,n,_,_=elements(p,c.t)
    template=e*c.x[:,0]+n*c.x[:,1]
    d=residual(q,template)
    b=r@d/(d@d)
    fixed=np.sum((r-d)**2)
    err=np.sqrt(np.sum((r-b*d)**2)/(len(r)-q.shape[1]-1)/(d@d))
    return dict(n=len(r),terms=nuisance,scale=b,scale_se=err,rss0=r@r,rss_fixed=fixed,rss_free=np.sum((r-b*d)**2),
                rms0=np.std(r),rms_fixed=np.std(r-d))


def companion_mass(scale,p,m1):
    f=(p[5]*scale/p[2])**3/(p[10]/365.25)**2
    return brentq(lambda m:m**3/(m1+m)**2-f,0.,10.)


def check():
    p,err,cov,m=data()
    t,y,s=rv()
    k,h,b,j,null,nom=profile(t,y,s,p)
    axis=p[5]/p[2]
    mass=companion_mass(1.,p,num(m,"m1"))
    model=k*h
    w=1/s**2
    center=lambda v:np.average(v,weights=w)
    series=[dict(bjd_tcb=jd+2455197.5+REF,phase=((jd-p[11])/p[10])%1,rv_kms=v,error_kms=e,
                 rv_minus_mean=v-center(y),nominal_kms=d-center(model)) for jd,v,e,d in zip(t,y,s,model)]
    save("hd_rv.csv",series)
    limit95=abs(b)+1.959964*j
    sini95=limit95*np.sin(np.deg2rad(p[8]))/k
    print("dark_mass",mass,"axis_au",axis,"catalogue",m)
    print("K, scale, err, chisq0, chisq_fixed, N",k,b,j,null,nom,len(y))
    print("predicted, measured ranges",np.ptp(model),np.ptp(y))
    # For unknown argument of periastron the two coefficients span all possible
    # rotations of the RV waveform. Project their joint confidence ellipse onto |K|.
    def any_arg(p):
        p=p.copy()
        p[...,6]=0.
        x=elements(p,t)[3]
        p[...,6]=90.
        y90=elements(p,t)[3]
        basis=np.stack((x,y90),axis=-1)
        basis-=np.average(basis,axis=-2,weights=w)[...,None,:]
        gram=(basis.swapaxes(-1,-2)*w)@basis
        bhat=np.linalg.solve(gram,(basis.swapaxes(-1,-2)@(w*y))[...,None])[...,0]
        return np.linalg.norm(bhat,axis=-1)+np.sqrt(chi2.ppf(.95,2)/np.linalg.eigvalsh(gram)[...,0])
    summary=dict(period_days=p[10],axis_mas=p[5],axis_au=axis,mass_dark_msun=mass,k_expected=k,
                 n_rv=len(y),rv_range=np.ptp(y),expected_range=np.ptp(model),chi2_constant=null,
                 chi2_orbit_best_sign=nom,k_fit=b,k_sigma=j,k_bound95=limit95,
                 faceon_limit_deg=np.rad2deg(np.arcsin(sini95)),k_bound95_any_arg=any_arg(p))
    print("K upper bound, fixed shape",limit95,"offset from face-on",summary["faceon_limit_deg"],
          "any argument",summary["k_bound95_any_arg"])
    rng=np.random.default_rng(20261215)
    samples=rng.multivariate_normal(p,cov,size=50000)
    use=(samples[:,9]>=0)&(samples[:,9]<.95)&(samples[:,8]>=0)&(samples[:,8]<=180)&(samples[:,5]>0)
    draws=samples[use]
    k_,_,b_,j_,null_,nom_=profile(t,y,s,draws)
    # Sensitivity to local covariance. These are diagnostic draws, not posterior probabilities.
    upper=any_arg(draws)
    summary.update(valid_draws=len(draws),draws_delta_chi2_under_9=np.sum(nom_-null_<9),
                   draws_median_k=np.median(k_),draws_1pct_k=np.quantile(k_,.01),
                   k_bound_any_arg_pct95=np.quantile(upper,.95))
    tests=[]
    for sid,label in [(A,"A"),(B,"B")]:
        for agis,mean in [(False,False),(False,True),(True,False),(True,True)]:
            c=curve(sid,agis,mean)
            for n in (5,7):
                for face in (False,True):
                    ptest=p.copy()
                    if face:
                        ptest[8]=180.
                    tests.append(dict(star=label,agis=int(agis),mean=int(mean),face_on=int(face),**al(c,ptest,n)))
    save("hd_astrometry.csv",tests)
    face_scale=next(z["scale"] for z in tests if z["star"]=="A" and z["terms"]==5 and
                    not z["agis"] and not z["mean"] and z["face_on"])
    summary["rescaled_faceon_mass"]=companion_mass(face_scale,p,num(m,"m1"))
    summary["rescaled_faceon_limit_deg"]=np.rad2deg(np.arcsin(sini95/face_scale))
    summary["chi2_orbit_plus_1kms_noise"]=profile(t,y,np.hypot(s,1.),p)[-1]
    summary["jackknife_max_k95"]=max(abs(bb)+1.959964*jj for bb,jj in (
        profile(t[mask],y[mask],s[mask],p)[2:4] for mask in ~np.eye(len(y),dtype=bool)))
    save("hd_check.csv",[summary])
    print("HD check",summary)


if __name__=="__main__":
    check()
