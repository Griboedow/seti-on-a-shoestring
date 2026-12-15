"""HD 219134 frequency multipliers for GBT UTC times.

frequency_ratio(mjd_utc, body='system', reference_mjd=None, draws=None)
handles scalars and arrays of arbitrary shape. Draws from ensemble(n, seed)
add a leading sample axis. Use the same draws for all timestamps and visits.
"""
from functools import lru_cache
import json
import numpy as np

if __package__:
    from .core import ROOT, C, GM, DAY, ANCHORS, MASS, MASS_SD, receiver, transit, anomaly, rvshape
else:
    from core import ROOT, C, GM, DAY, ANCHORS, MASS, MASS_SD, receiver, transit, anomaly, rvshape

PLANETS=('b','c','d','f','h')


@lru_cache(maxsize=1)
def _fits():
    return json.loads((ROOT/'fit.json').read_text(encoding='utf-8'))


def nominal(solution='nominal'):
    """A single parameter dictionary, also useful for explicit sensitivity tests."""
    x=_fits()[solution]['values'].copy()
    x.update(mass=MASS,perspective_scale=1.)
    for k in ('b','c'):
        x[k+'_P'],x[k+'_Tc'],x[k+'_i']=transit(k)
        x.setdefault(k+'_ec',0.)
        x.setdefault(k+'_es',0.)
    return x


def ensemble(n,seed=219134,solution='nominal',timing_floor_s=120.,b_eccentricity_sd=0.):
    """Correlated orbit draws with separate timing, inclination and mass errors.

    The default b orbit is circular. Use solution='free_b' to propagate
    spectroscopic eccentricity, or b_eccentricity_sd for a small forced component.
    The timing floor is applied independently to each transit anchor.
    """
    if n<1:raise ValueError('n must be positive')
    rng=np.random.default_rng(seed)
    fit=_fits()[solution]
    x=nominal(solution)
    names=fit['names']
    cov=np.array(fit['covariance'])
    mu=np.array([x[k] for k in names])
    sample=rng.multivariate_normal(mu,cov,n)
    out=dict(zip(names,sample.T))
    out['mass']=rng.normal(MASS,MASS_SD,n)
    out['perspective_scale']=1+rng.normal(0.,.00034,n)
    for k in ('b','c'):
        a,b,count,sd1,sd2,inc,di=ANCHORS[k]
        t1=rng.normal(a,np.hypot(sd1,timing_floor_s/DAY),n)
        t2=rng.normal(b,np.hypot(sd2,timing_floor_s/DAY),n)
        out[k+'_P']=(t2-t1)/count
        out[k+'_Tc']=t1
        out[k+'_i']=np.deg2rad(rng.normal(inc,di,n))
        for key in ['ec','es']:
            name=k+'_'+key
            if name not in out:out[name]=rng.normal(0.,b_eccentricity_sd,n)
    return out


def _stellar_rv(t,p):
    total=0.
    for k in PLANETS:
        total+=p[k+'_K']*rvshape(t,p[k+'_P'],p[k+'_Tc'],p[k+'_ec'],p[k+'_es'],p.get(k+'_i',np.pi/2))
    return total


def _orbital_log(t,p,body,light_time=True,relativistic=True):
    """Source-frame Doppler term relative to a constant system frequency."""
    if body=='system':return 0.
    if body=='star':
        return -np.log1p(_stellar_rv(t,p)/C)
    k=body
    period,epoch=p[k+'_P'],p[k+'_Tc']
    ec,es,inc=p[k+'_ec'],p[k+'_es'],p[k+'_i']
    ms=p['mass']
    # K_relative includes the small mass contribution of the planet.
    n=2*np.pi/(period*DAY)
    si=np.sin(inc)
    sq=np.sqrt(1-ec*ec-es*es)
    wave=(GM*ms*n)**(1/3)
    speed=wave
    for _ in range(2):
        speed=wave/(1-p[k+'_K']*sq/(speed*si))**(1/3)
    axis=speed/n
    epoch_dyn=t
    for iteration in range(3 if light_time else 1):
        angle,e,r,angle0,r0=anomaly(epoch_dyn,period,epoch,ec,es,inc)
        if light_time and iteration<2:
            # Positive z shortens the light path. The transit time is an
            # arrival-time anchor, so remove the delay at conjunction too.
            epoch_dyn=t+axis*si*(r*np.sin(angle)-r0*np.sin(angle0))/(C*DAY)
    toward=speed*si/sq*(np.cos(angle)+ec)-_stellar_rv(epoch_dyn,p)
    ans=-np.log1p(-toward/C)
    if relativistic:
        # Keep the variable part of the transverse and gravitational shift.
        # Constant redshifts and the mean transverse term are unobservable.
        ans-=((speed/C)**2+GM*ms/(axis*C*C))*(1/r-1)
    return ans


def frequency_ratio(mjd_utc,body='system',reference_mjd=None,draws=None,*,solution='nominal',
                    light_time=True,relativistic=True):
    """Return received frequency divided by a common reference frequency.

    Positive frequency slopes indicate rising topocentric frequency. Pass the
    same time-independent reference_mjd to all calls when normalizing across
    scans. A scalar reference is in MJD UTC at GBT, including for OFF scans.
    Omitting it leaves the absolute systemic frequency factor unspecified.
    All directions always refer to the moving HD 219134 system.
    """
    if body not in ('system','star','b','c'):
        raise ValueError("body must be 'system', 'star', 'b', or 'c'")
    times=np.asarray(mjd_utc,dtype=float)
    flat=times.ravel()
    if reference_mjd is not None:
        flat=np.r_[flat,float(reference_mjd)]
    t,base,_,perspective=receiver(flat)
    if draws is None:
        p=nominal(solution)
        shape=times.shape
    else:
        p={k:np.asarray(v,dtype=float)[:,None] for k,v in draws.items()}
        shape=(len(p['mass']),)+times.shape
        base=base[None,:]-(p['perspective_scale']-1.)*perspective[None,:]/C
    logratio=base+_orbital_log(t,p,body,light_time,relativistic)
    if reference_mjd is not None:
        logratio=logratio[...,:-1]-logratio[...,-1:]
    return np.exp(logratio).reshape(shape)
