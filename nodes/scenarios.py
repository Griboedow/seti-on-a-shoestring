"""Inclination sensitivity conditioned on BOTH transits, including unknown signs."""
import numpy as np
import pandas as pd
from scipy.special import i0e, expit
from response import CAT, PRED, ROOT, Response, THETA, clock, values, write

FITS = pd.read_csv(ROOT/"orbit_fits.csv")
DR = FITS[FITS.reference=="Q1-Q17 DR25 KOI Table"].set_index("pl_name")
BATCH = 24
PROPOSE = 100000
COUNT = 4096
ECCOUNT = 1024


def kepler(a,ci,phase,e,omega):
    """Eccentric projection at phase in radians from minimum projected separation."""
    si2 = 1-ci*ci
    lam = np.pi/2
    for _ in range(5):
        f = lam-omega
        lam = np.pi/2-.5*np.arcsin(2*e*np.sin(f)/(1+e*np.cos(f))*(1/si2-np.sin(lam)**2))
    f = lam-omega
    g = np.sqrt(1-e**2)
    E0 = np.arctan2(g*np.sin(f),e+np.cos(f))
    M = E0-e*np.sin(E0)+phase
    E = M+e*np.sin(M)
    for _ in range(4):
        E -= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x0 = a*(np.cos(E)-e)
    y0 = a*g*np.sin(E)
    c,s = np.cos(omega),np.sin(omega)
    x = y0*s-x0*c
    d = x0*s+y0*c
    return x,d*ci,d*np.sqrt(si2)


def phase(t,p,measured):
    delay = clock(t,values(p.name)) if measured else 0.
    return (t-p.koi_time0bk-delay)*(2*np.pi/p.koi_period)


def split(rng,p,n):
    fit = DR.loc[p.kepler_name]
    assert np.isclose(p.koi_impact,fit.pl_imppar)
    left,right = -fit.pl_impparerr2,fit.pl_impparerr1
    assert min(left,right)>0
    sig = np.where(rng.random(n)<left/(left+right),-left,right)
    return fit.pl_imppar+sig*abs(rng.normal(size=n))


def draw(rng,planets,sigma,escale,n):
    # Reference orientation is uniform in cos(i), so converting a likelihood
    # drawn in absolute b to a density in |cos(i)| adds one inverse scale factor.
    b = np.array([split(rng,p,PROPOSE) for p in planets])
    a = np.array([p.a_R for p in planets])[:,None]
    radius = np.array([p.r_R for p in planets])[:,None]
    if escale:
        e = rng.rayleigh(escale,b.shape)
        omega = rng.uniform(-np.pi,np.pi,b.shape)
    else:
        e = omega = np.zeros_like(b)
    factor = a*(1-e*e)/(1+e*np.sin(omega))
    c = b/factor
    valid = ((b>=0)&(b<=1+radius)&(c<1)).all(axis=0)
    kappa = np.deg2rad(sigma)**-2
    parallel = np.prod(np.sqrt(1-c*c),axis=0)
    cross = kappa*c.prod(axis=0)
    # Exact Fisher orientation weight integrated over the node and both signs.
    logw = (kappa*(parallel-1)+np.log(i0e(kappa*parallel))+
            np.logaddexp(cross,-cross)-np.log(factor).sum(axis=0))
    logw[~valid] = -np.inf
    w = np.exp(logw-logw.max())
    w /= w.sum()
    i = rng.choice(PROPOSE,n,p=w)
    sign = np.where(rng.random(n)<expit(2*cross[i]),1.,-1.)
    angle = rng.vonmises(0.,kappa*parallel[i])
    cos = c[:,i].copy()
    cos[1] *= sign
    mutual = np.arccos(np.clip(cos.prod(axis=0)+parallel[i]*np.cos(angle),-1,1))
    return dict(ci=cos,e=e[:,i],omega=omega[:,i],angle=angle,
                same_probability=w@expit(2*cross),ess=1/(w@w),median_mutual_deg=np.degrees(np.median(mutual)))


def projected(planet,phase,ci,e,omega):
    if np.any(e):
        return kepler(planet.a_R,ci,phase,e,omega)
    x = planet.a_R*np.sin(phase)
    q = planet.a_R*np.cos(phase)
    return x,q*ci,q*np.sqrt(1-ci**2)


def simulate(r,planets,data,measured):
    phases = [phase(r.t,p,measured) for p in planets]
    samples = []
    for i in range(0,len(data["angle"]),BATCH):
        draw = np.s_[i:i+BATCH]
        th = data["angle"][draw,None,None]
        si,co = np.sin(th),np.cos(th)
        (x,y,z),(u,v,w) = [projected(p,ph,*[data[k][j,draw,None,None] for k in ("ci","e","omega")])
                            for j,(p,ph) in enumerate(zip(planets,phases))]
        d2 = (x-u*co+v*si)**2+(y-u*si-v*co)**2
        ok = (x*x+y*y>(1+planets[0].r_R)**2)&(u*u+v*v>(1+planets[1].r_R)**2)
        ok &= (z<w)&(d2>planets[1].r_R**2)&(d2<((w-z)*np.tan(THETA))**2)
        samples.append(r.scores(ok.mean(axis=-1)))
    return tuple(np.concatenate(s) for s in zip(*samples))


def main():
    out,windows = [],[]
    for row in PRED.itertuples():
        rng = np.random.default_rng([823048,row.kic])
        r = Response(row)
        planets = [CAT.loc[k] for k in (row.src,row.dst)]
        for sigma,escale in ((.5,0.),(1.5,0.),(3.,0.),(1.5,.02)):
            data = draw(rng,planets,sigma,escale,ECCOUNT if escale else COUNT)
            for measured in ([False,True] if sigma==1.5 and escale==0 else [False]):
                d,s,ep = simulate(r,planets,data,measured)
                lo,med,hi = np.quantile(s,[.16,.5,.84])
                half = np.mean(s>=.5)
                out.append(dict(kic=row.kic,source=row.source,receiver=row.receiver,sigma_deg=sigma,
                     eccentric_scale=escale,observed_clock=measured,n=len(s),ess=data["ess"],
                     same_probability=data["same_probability"],median_mutual_deg=data["median_mutual_deg"],
                     p_half=half,mc_se=np.sqrt(half*(1-half)/len(s)),mean_response=s.mean(),
                     r16=lo,r50=med,r84=hi,p_half_direct=np.mean(d>=.5),
                     mean_half_episodes=(ep>=.5).sum(axis=1).mean(),
                     mean_missed_episodes=(ep<=0).sum(axis=1).mean()))
                if sigma==1.5 and not measured:
                    w = r.windows()
                    w["eccentric_scale"] = escale
                    w["p_half_direct"] = (ep>=.5).mean(axis=0)
                    w["p_missed"] = (ep<=0).mean(axis=0)
                    windows.append(w)
                print(row.source,sigma,escale,measured,round(half,3),round(med,3),flush=True)
    write(pd.DataFrame(out),"scenarios.csv")
    write(pd.concat(windows),"windows.csv")


if __name__=="__main__":
    main()
