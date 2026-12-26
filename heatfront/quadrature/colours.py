"""Illustrate photon-weighted wavelengths in a flat 600–1,000 nm response."""
import numpy as np
import pandas as pd

T=3220.


def phot(w,t):
    return (800/w)**4/np.expm1(1.4387768775e7/(w*t))


def mean(w,f):
    return np.trapezoid(f*w,w)/np.trapezoid(f,w)


def toy(w):
    base=phot(w,T)
    m=mean(w,base)
    deriv=phot(w,T+.05)-phot(w,T-.05)
    beaming=mean(w,deriv)
    rows=[]
    for flare in (8000.,12000.):
        hot=mean(w,phot(w,flare))
        for spot in (2600.,2800.,3000.):
            missing=mean(w,base-phot(w,spot))
            rows.append(dict(flare=flare,spot=spot,base_nm=m,hot_nm=hot,deficit_nm=missing,
                             boost_nm=beaming,p=(m-missing)/(m-hot),q=(m-beaming)/(m-hot),
                             relative=(missing-beaming)/(m-hot)))
    return pd.DataFrame(rows)


if __name__=="__main__":
    table=toy(np.linspace(600,1000,16001))
    np.testing.assert_allclose(table,toy(np.linspace(600,1000,8001)),rtol=1e-6)
    print(table.to_string(index=False))
    table.to_csv("planck.csv",index=False,float_format="%.9g")
