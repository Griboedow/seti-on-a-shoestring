"""Outcome-independent controls and exact conditional test for disjoint pairs."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import hypergeom
from geometry import unit

def control_features(d):
    # Proxies for temperature, apparent photospheric flux, multiplicity/metallicity,
    # exposure depth, sky background and kinematic age. No W3 measurement is used.
    return np.column_stack([d.bp_rp/.12,d.proxy/.35,d.cmd/.32,
                            np.abs(d.ecl_lat)/25,np.abs(d.b)/25,np.log1p(d.lsr)/.6])

def thresholds(d,paired,colour):
    """256 field controls per endpoint, disjoint from all frozen pair endpoints."""
    ok=np.isfinite(colour)
    pool=(~paired)&ok
    chosen=paired&ok
    assert pool.sum()>=256
    coords=control_features(d)
    tree=cKDTree(coords[pool])
    field=colour[pool]
    q=np.full((3,len(d)),np.nan)
    for ids in np.array_split(np.flatnonzero(chosen),max(1,int(chosen.sum()/1024))):
        nn=tree.query(coords[ids],k=256)[1]
        q[:,ids]=np.quantile(field[nn],[.05,.5,.95],axis=1)
    return q

def blocks(d,p):
    """Partition without the approach sign or IR values. Each star appears once."""
    i,j=p.i.to_numpy(),p.j.to_numpy()
    a=unit(d.ra,d.dec)[0]
    middle=(a[i]+a[j])/2
    middle/=np.linalg.norm(middle,axis=1)[:,None]
    def ends(col):
        z=np.asarray(col)
        return np.sort(np.column_stack([z[i],z[j]]),axis=1)
    features=np.column_stack([middle/.42,abs(p.t)/65.,p.b/.55,p.v/34.,
                              np.log(p.angle)/1.20,ends(d.bp_rp)/.95,ends(d.proxy)/1.10,
                              ends(np.log1p(d.lsr))/.92,ends(abs(d.ecl_lat))/36.,ends(abs(d.b))/30.])
    def split(idx):
        if len(idx)<=96:
            yield idx
        else:
            sub=features[idx]
            k=sub.var(axis=0).argmax()
            left,right=np.array_split(idx[np.argsort(sub[:,k],kind='stable')],2)
            yield from split(left)
            yield from split(right)
    return list(split(np.arange(len(p))))

def exact(groups,past,red):
    """Conditional upper tail for the number of post-encounter double outliers."""
    pmf=np.array([1.])
    for g in groups:
        n=int(red[g].sum())
        if n>0:
            pmf=np.convolve(pmf,hypergeom.pmf(np.arange(n+1),len(g),int(past[g].sum()),n))
    observed=int(np.sum(red&past))
    assert np.isclose(pmf.sum(),1,atol=1.e-8)
    return float(pmf[observed:].sum()),float(np.arange(len(pmf))@pmf)
