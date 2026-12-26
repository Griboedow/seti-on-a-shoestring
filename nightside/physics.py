"""Upper envelopes for mixtures of Lambertian blackbody emitters."""
from pathlib import Path
import numpy as np
from astropy.constants import h,c,k_B,G,M_sun,R_sun
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
X = brentq(lambda x:4*(1-np.exp(-x))-x,1.,6.)
C2 = (h*c/k_B).value*1.e9


def shape(x):
    return x**4/np.expm1(x)


def factor(temperature,band=(420,900)):
    return shape(X)/np.min(shape(C2/(np.array(band)*temperature)))


def bound(r,teff):
    k = np.sqrt(r.koi_depth/1.e6)
    a = (G.value*r.koi_smass*M_sun.value*(r.koi_period*86400/(2*np.pi))**2)**(1/3)
    ar = a/(r.koi_srad*R_sun.value)
    if not (teff>0 and ar>1+k and k>0 and 0<=r.koi_impact<1-k):
        return None
    scale = 1.e6*(k/ar)**2
    new = max(factor(teff+v,(350,1050)) for v in [-300,300])
    return dict(k=k,ar=ar,teff=teff,scale=scale,bound=scale*factor(teff),
                stress=scale*new*1.25**2/.8**(2./3.))


def overlap(z,k):
    """Fraction of the smaller disk hidden by the unit disk."""
    inside = z<=1.-k
    edge = (z<1.+k)&(~inside)
    a = z[edge]
    u = np.clip((a*a+1.-k*k)/(2.*a),-1.,1.)
    v = np.clip((a*a+k*k-1.)/(2.*a*k),-1.,1.)
    area = np.arccos(u)+k*k*np.arccos(v)-a*np.sqrt(np.maximum(0.,1.-u*u))
    f = inside.astype(float)
    f[edge] = np.clip(area/(np.pi*k*k),0.,1.)
    return f


def eclipse(x,k,b,dur,dt):  # units of orbital period
    sub = x[:,None]+dt*((np.arange(15)+.5)/15-.5)
    z = np.sqrt(b*b+((1+k)**2-b*b)*(np.sin(2*np.pi*sub)/np.sin(np.pi*dur))**2)
    return np.mean(overlap(z,k)*(np.abs(sub)<.25),axis=1)
