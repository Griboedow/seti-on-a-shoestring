"""Predict effective wavelengths of a Doppler perturbation in the actual TESS band."""
import sys

from astropy.io import fits
import numpy as np
import pandas as pd

from retrieve import CACHE,INPUT,atmos,read_xp
from colours import phot
from mixture import V,WD


def measure(spectrum,w,filter_,boost=1.):
    # F_lambda(D lambda) D^5: change variable to the rest wavelength.
    trans=np.interp(w/boost,*filter_,left=0.,right=0.)
    photons=spectrum*w*trans*boost**3
    return np.array([np.trapezoid(photons,w),np.trapezoid(photons*w/boost,w)])


def lam(counts):
    return counts[1]/counts[0]


def delta(count,velocity,f):
    D=np.sqrt((1+velocity)/(1-velocity))
    return (count(f,D)-count(f,1/D))/2


def angular(spectrum,mu,power=1):
    # Linear interpolation of intensity between the actual mu nodes, zero
    # below the first one. Two Gauss points integrate each cubic exactly.
    assert mu[0]>0 and mu[-1]==1 and np.all(np.diff(mu)>0)
    weights=np.zeros_like(mu)
    gap=np.diff(mu)
    for f in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
        u=.5*gap*(mu[:-1]+f*gap)**power
        weights[:-1]+=u*(1-f)
        weights[1:]+=u*f
    return weights@spectrum


def model_grid():
    data={}
    for t in (3200,2600,2800,3000):
        with fits.open(CACHE/atmos(t),memmap=False) as ff:
            a=ff[0]
            h=a.header
            assert h["PHXTEFF"]==t and h["PHXLOGG"]==5. and h["CUNIT1"]=="Angstrom"
            x=(h["CRVAL1"]+np.arange(h["NAXIS1"])*h["CDELT1"])/10
            mu=ff[1].data.astype(float)
            keep=(x>300)&(x<1200)
            out=angular(a.data[:,keep].astype(float),mu)
            if data:
                assert np.array_equal(w,x[keep])
            w=x[keep]
            data[t]=out
    return w,data


def integrate(source,w,throughput,star,spots):
    count=lambda f,D=1.:measure(f,w,throughput,D)
    base=count(star)
    wd=phot(w,6674)/w
    star=star/base[0]*(1-WD)
    wd=wd/count(wd)[0]*WD
    counts=count(star)
    dm=delta(count,V,star)
    dw=delta(count,-V*.27/.804,wd)
    db=dm+dw
    # The derivative of a boosted Planck spectrum is its temperature derivative.
    test=delta(count,V,phot(w,3220)/w)
    exact=(count(phot(w,3220*np.exp(V))/w)-count(phot(w,3220*np.exp(-V))/w))/2
    np.testing.assert_allclose(test,exact,rtol=3e-4)
    for spot,f in spots.items():
        deficit=lam(count(f))
        for flare in (8000,12000):
            hot=lam(count(phot(w,flare)/w))
            width=lam(counts)-hot
            yield dict(input=source,spot=spot,flare=flare,star_nm=lam(counts),
                       hot_nm=hot,deficit_nm=deficit,boost_M_nm=lam(dm),boost_nm=lam(db),
                       beam_ppm=db[0]*1e6,M_coefficient=dm[0]/(V*counts[0]),
                       p=(lam(counts)-deficit)/width,q=(lam(counts)-lam(db))/width,
                       relative=(deficit-lam(db))/width)


def xp_inputs(xp,w,throughput):
    x,f=xp
    count=lambda f:measure(f,w,throughput)[0]
    wd=phot(w,6674)/w
    cool=phot(w,3220)/w
    slopes=(x>=990)&(x<=1020)
    slope=np.polyfit(np.log(x[slopes]),np.log(f[slopes]),1)[0]
    for name,tail in [("planck",cool),("flat",np.ones_like(w)),("power",np.power(w/1020,slope))]:
        core=(w>=990)&(w<=1020)
        data=np.interp(w,x,f)
        scale=np.median(data[core])/np.median(tail[core])
        data[w>1020]=scale*tail[w>1020]
        M=data/count(data)-WD*wd/count(wd)
        yield "XP_"+name,M


def compute(response,xp=True,phoenix=False,primary=True):
    data=[]
    if phoenix:
        w,grid=model_grid()
        spots={t:grid[3200]-grid[t] for t in (2600,2800,3000)}
        for temp,pred in pd.read_csv(INPUT/"spot_colours.csv").query('band=="TESS"')[["temp","disk_ratio"]].values:
            ratio=measure(grid[temp],w,response)[0]/measure(grid[3200],w,response)[0]
            if primary:
                np.testing.assert_allclose(ratio,pred,rtol=1e-4)
        data.extend(integrate("PHOENIX",w,response,grid[3200],spots))
    else:
        w=np.arange(330,1200,.015)
    star=phot(w,3220)/w
    planck={t:star-phot(w,t)/w for t in (2600,2800,3000)}
    data.extend(integrate("blackbody",w,response,star,planck))
    if xp:
        spectrum=read_xp((CACHE/"xpdr3.zip").read_bytes())
        for name,M in xp_inputs(spectrum,w,response):
            data.extend(integrate(name+"_mixed",w,response,M,planck))
            fixed={t:M*f/star for t,f in planck.items()}
            data.extend(integrate(name+"_fixed",w,response,M,fixed))
            if phoenix:
                data.extend(integrate(name+"_PHX",w,response,M,spots))
    tab=pd.DataFrame(data)
    print(tab.groupby("input")[["M_coefficient","beam_ppm","star_nm","boost_nm","boost_M_nm"]].mean().to_string())
    print(tab.groupby("input").relative.agg(["min","max"]))
    return tab


if __name__=="__main__":
    response=np.loadtxt(CACHE/"tess.csv",delimiter=",",skiprows=7).T
    tab=compute(response,"--no-xp" not in sys.argv,"--phoenix" in sys.argv)
    tab.to_csv("spectral.csv",index=False,float_format="%.9g")
