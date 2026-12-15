"""Convert a reference W2 magnitude to blackbody radius and luminosity."""
from pathlib import Path
import numpy as np,pandas as pd
from astropy.io import fits
from scipy.constants import h,c,k,astronomical_unit,Stefan_Boltzmann
ROOT=Path(__file__).resolve().parent
DATA=ROOT.parent/'infrared'/'data'
def main():
    v=fits.getdata(DATA/'vega.fits',1)
    lam,q=np.loadtxt(DATA/'RSR-W2.txt',usecols=(0,1)).T
    # CALSPEC cgs flux per Angstrom to SI per metre.
    f0=np.interp(lam*1.e4,v['WAVELENGTH'],v['FLUX'])*1.e7
    meters=lam*1.e-6
    vega=np.trapezoid(f0*q*meters,meters)
    rows=[]
    for temp in (100,200,300,450,600,800,1000,1500,2000):
        surface=2*np.pi*h*c**2/meters**5/np.expm1(h*c/k/temp/meters)
        rate=np.trapezoid(surface*q*meters,meters)
        for au in (550,1000,5000):
            for mag in (15.34,16.08):
                radius=au*astronomical_unit*np.sqrt(vega*10**(-.4*mag)/rate)
                power=4*np.pi*radius**2*Stefan_Boltzmann*temp**4
                rows.append(dict(K=temp,au=au,W2=mag,radius_km=radius/1.e3,luminosity_W=power))
    d=pd.DataFrame(rows)
    d.to_csv(ROOT/'scale.csv',index=False)
    print(d[(d.au==550)&(d.W2==16.08)].to_string(index=False))
if __name__=='__main__':main()
