"""Fit a phase-locked photocentre orbit constrained by the primary velocity."""
from equations import *
from scipy.optimize import least_squares, brentq
import sys

def companion(inc,mass=MASS,fm=FM):
    # Solve s^3 m2^3 = f(m1+m2)^2 for the unique positive root.
    s=np.sin(inc)
    c=fm/s**3
    x=c+2*mass
    for _ in range(10):
        x-=(x-c*(1+mass/x)**2)/(1+2*c*mass*(1+mass/x)/x**2)
    return x

def orbit_vector(params,hand,flux,mass=MASS,fm=FM,ap=APROJ):
    inc,omega=params
    ct,st=np.cos(omega),np.sin(omega)
    z=np.cos(inc)*hand
    m2=companion(inc,mass,fm)
    factor=1-flux*(1+mass/m2)
    carry=ap/np.sin(inc)*factor
    return carry*np.array([ct,st,-st*z,ct*z])

def estimate(A,U,y,flux=0.,mass=MASS,fm=FM,ap=APROJ,fixed=None,both=True):
    # Eliminate every astrometric nuisance term except parallax. For any
    # orientation and inclination the parallax column includes the orbital term.
    sky=A[:,[k for k in range(A.shape[1]) if k!=4]]
    r=residual(sky,np.column_stack([y,A[:,4],U]))
    target,x,O=r[:,0],r[:,1],r[:,2:]
    beta=np.linalg.lstsq(r[:,1:],target,rcond=None)[0]
    vr=beta[1:]
    angle=np.arctan2(vr[1],vr[0])
    guess=1 if vr[0]*vr[3]-vr[1]*vr[2]>=0 else -1
    choices=[]
    for hand in ([guess,-guess] if both else [guess]):
        def unpack(p):
            return (p[0],p[1]) if fixed is None else (np.deg2rad(fixed),p[0])
        def objective(p,full=False):
            u=orbit_vector(unpack(p),hand,flux,mass,fm,ap)
            col=x+O@u
            parallax=(target@col)/(col@col)
            rem=target-parallax*col
            if full:return rem,parallax,u
            return rem
        p0=[.613,angle] if fixed is None else [angle]
        bounds=([np.deg2rad(10),-np.inf],[np.pi/2,np.inf]) if fixed is None else (-np.inf,np.inf)
        opt=least_squares(objective,p0,bounds=bounds,max_nfev=80,ftol=1.e-11,xtol=1.e-11,gtol=1.e-10)
        assert opt.success
        rem,parallax,u=objective(opt.x,True)
        inc,theta=unpack(opt.x)
        m2=companion(inc,mass,fm)
        a1=ap/np.sin(inc)
        sep=a1*(1+mass/m2)
        major=parallax*a1*(1-flux*(1+mass/m2))
        row=dict(flux=flux,hand=hand,theta_deg=np.rad2deg(theta)%360,inc_deg=np.rad2deg(inc),wd_mass=m2,
             md_mass=mass,parallax=parallax,a1_au=a1,separation_au=sep,major_mas=major,minor_mas=major*np.cos(inc),
             rss=rem@rem,rms=np.mean(rem*rem)**.5,n=len(y),**{k:v for k,v in zip(ORB,parallax*u)})
        choices.append(row)
    return min(choices,key=lambda a:a['rss'])

def conditional(m):
    results=[]
    for dataset,L in [('all',m),('early',m[m.train]),('late',m[~m.train]),
                      ('extra_scan_terms',m),('used_by_agis',visits(inputs('binary'),True))]:
        A,U,y,g=arrays(L,extra=dataset=='extra_scan_terms')
        for flux in [0.,.01,.03]:
            for inc in [None,27.8,36.3]:
                row=estimate(A,U,y,flux=flux,fixed=inc)
                results.append(dict(dataset=dataset,fixed='no' if inc is None else str(inc),**row))
    f=pd.DataFrame(results)
    print(f[(f.dataset=='all')|((f['fixed']=='no')&(f.flux==0))][['dataset','fixed','flux','inc_deg','wd_mass','parallax','major_mas','minor_mas','rss','rms','hand']].round(5).to_string(index=False),flush=True)
    f.to_csv(ROOT/'solutions.csv',index=False,float_format='%.13g')
    return f

def free(m):
    out=[]
    for label,b in [('all',m),('early',m[m.train]),('late',m[~m.train])]:
        A,U,y,g=arrays(b)
        X=np.c_[A,U]
        sol=np.linalg.lstsq(X,y,rcond=None)[0]
        v=sol[-4:]
        a,minor=axis(v)
        dot=v[:2]@v[2:]/(np.linalg.norm(v[:2])*np.linalg.norm(v[2:]))
        out.append(dict(dataset=label,observations=len(b),**{k:x for k,x in zip(SKY+ORB,sol)},major_mas=a[0],
                   minor_mas=minor[0],inc_deg=np.degrees(np.arccos(minor[0]/a[0])),angle_deg=np.degrees(np.arccos(dot)),
                   rms=np.mean((y-X@sol)**2)**.5,rms_null=np.mean(residual(A,y)**2)**.5))
    pd.DataFrame(out).to_csv(ROOT/'free.csv',index=False,float_format='%.13g')

def bootstrap(m,n=2000):
    rng=np.random.default_rng(18171817)
    A,U,y,g=arrays(m)
    when=m.bjd.to_numpy()
    idx=[np.flatnonzero(g==k) for k in np.unique(g)]
    out=[]
    for i in range(n):
        Draw=np.concatenate([idx[k] for k in rng.integers(0,len(idx),len(idx))])
        p=rng.normal(P,.00000048)
        ep=rng.normal(T0,.00029)
        m1=rng.normal(MASS,.01)
        ap=rng.normal(APROJ,.0000089)
        fm=FM*(ap/APROJ)**3*(P/p)**2
        # Apply the change in phase at the visit center to the exact CCD average.
        d=2*np.pi*((when-ep)/p-(when-T0)/P)
        Q=rotate(U,d)
        for flux in (0.,.01,.03):
            f=estimate(A[Draw],Q[Draw],y[Draw],flux=flux,mass=m1,fm=fm,ap=ap,both=False)
            out.append(dict(trial=i,flux=flux,period=p,epoch=ep,aproj=ap,fm=fm,**{k:f[k] for k in
                ['hand','theta_deg','inc_deg','wd_mass','md_mass','parallax','separation_au','major_mas','minor_mas','rms']}))
        if (i+1)%200==0:print('bootstrap',i+1,flush=True)
    b=pd.DataFrame(out)
    b['theta_signed']=(b.theta_deg+180)%360-180
    q=b.groupby('flux')[['inc_deg','wd_mass','parallax','theta_signed','major_mas','minor_mas','separation_au']].quantile([.025,.16,.50,.84,.975])
    print(q.round(5).to_string(),flush=True)
    q.index.names=['flux','quantile']
    q.to_csv(ROOT/'intervals.csv',float_format='%.11g')
    b.to_csv(ROOT/'samples.csv.gz',index=False,float_format='%.12g',compression=dict(method='gzip',mtime=0))

def check():
    for m in [.2,.27,.31]:
        for ang in np.deg2rad([10,25,36,60,88]):
            truth=brentq(lambda x:x**3*np.sin(ang)**3/(m+x)**2-FM,.01,100.)
            assert abs(truth-companion(ang,m))<1.e-10
    b=inputs('binary')
    m=visits(b)
    A,U,y,g=arrays(m)
    for sign in [-1,1]:
        for incl in [27.8,36.3]:
            for light in [.00,.03]:
                parallax=61.43
                theta=1.84
                orbit=orbit_vector([np.deg2rad(incl),theta],sign,light)
                fake=A@np.array([.3,-.1,291.,-788.,parallax])+parallax*U@orbit
                r=estimate(A,U,fake,flux=light)
                assert abs(r['inc_deg']-incl)<1.e-5 and r['hand']==sign and r['rms']<1.e-8
    return m

if __name__=='__main__':
    m=check()
    free(m)
    conditional(m)
    if '--fast' not in sys.argv:bootstrap(m)
