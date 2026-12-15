"""Random-viewing geometry for fixed osculating architectures, independent of flux."""
import numpy as np
import pandas as pd
from scipy.stats import qmc
from dynamics import FITS, STATE, STARS, R_SUN, R_EARTH, G
from response import PRED, write

POWER = 16
REPS = 12


def geometry(host,common):
    s = STATE[STATE.host==host]
    q = s[["x","y","z"]].values
    v = s[["vx","vy","vz"]].values
    mu = G*(s.Mstar+s.Mp).values
    h = np.cross(q,v)
    n = h/np.linalg.norm(h,axis=-1)[:,None]
    e = np.cross(v,h)/mu[:,None]-q/np.linalg.norm(q,axis=-1)[:,None]
    assert np.allclose(np.linalg.norm(e,axis=-1),s.e,atol=1.e-10,rtol=0.)
    if common:
        # Keep each line-of-sight inclination unchanged. Rotate the exact
        # osculating angular momenta and eccentricity vectors together.
        angle = -np.arctan2(-n[:,1],n[:,2])
        for z in [n,e]:
            z[:,1],z[:,2] = z[:,1]*np.cos(angle)-z[:,2]*np.sin(angle),z[:,1]*np.sin(angle)+z[:,2]*np.cos(angle)
        assert np.allclose(n[:,1],0.)
    radii = STARS.loc[host,"radius"]*R_SUN+FITS.loc[s.koi].radius_Earth.values*R_EARTH
    return dict(zip(s.koi,zip(n,e,radii/s.a.values)))


def transiting(obs,n,e,h):
    """Minimum projected separation on the front side, relative to a."""
    ecc = np.linalg.norm(e)
    c = obs@n
    yes = abs(c)<=h/(1+ecc)
    test = (~yes)&(abs(c)<h/(1-ecc))
    if not np.any(test):
        return yes
    si2 = 1-c[test]**2
    ec = obs[test]@e/np.sqrt(si2)
    es = obs[test]@np.cross(n,e)/np.sqrt(si2)
    delta = 0.
    for _ in range(5):
        d = np.cos(delta)
        u = np.sin(delta)
        delta = -.5*np.arcsin(2*(es*d+ec*u)/(1+ec*d-es*u)*(1/si2-d*d))
    dist = (1-ecc*ecc)/(1+ec*np.cos(delta)-es*np.sin(delta))
    yes[test] = dist*np.sqrt(c[test]**2+si2*np.sin(delta)**2)<h
    return yes


def probability(orbits,seed):
    # Uniform solid angle inside the narrowest necessary transit band.
    n,e,h = min(orbits,key=lambda x:x[2]/(1-np.linalg.norm(x[1])))
    band = h/(1-np.linalg.norm(e))
    p = np.cross(n,[1.,0.,0.])
    p /= np.linalg.norm(p)
    q = np.cross(n,p)
    outcomes = []
    assert all(transiting(np.array([[1.,0.,0.]]),*item)[0] for item in orbits)
    for rep in range(REPS):
        u,v = qmc.Sobol(d=2,scramble=True,seed=seed+rep).random_base2(POWER).T
        x = band*(2*u-1)
        y = np.sqrt(1-x*x)*np.sin(2*np.pi*v)
        z = np.sqrt(1-x*x)*np.cos(2*np.pi*v)
        obs = x[:,None]*n+y[:,None]*p+z[:,None]*q
        visible = np.ones(len(x),bool)
        for item in orbits:
            visible &= transiting(obs,*item)
        outcomes.append(visible.mean()*band)
    return dict(p=np.mean(outcomes),replicate_se=np.std(outcomes,ddof=1)/np.sqrt(REPS))


def main():
    rows = []
    for row in PRED.itertuples():
        host = int(float(row.src[1:]))
        if host not in STARS.index:
            continue
        for common in (False,True):
            models = geometry(host,common)
            for subset in ["pair","all"]:
                use = [models[row.src],models[row.dst]] if subset=="pair" else list(models.values())
                out = probability(use,row.kic)
                rows.append(dict(kic=row.kic,source=row.source,receiver=row.receiver,common_node=common,
                           subset=subset,bodies=len(use),**out))
    write(pd.DataFrame(rows),"viewing.csv")


if __name__=="__main__":
    main()
