"""Planet Doppler templates from astrometry, published transits and scan times.

This step uses no hit frequencies, powers or drifts.
"""
from functools import lru_cache
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.constants import c, GM_sun, M_earth, M_sun
from astropy.time import Time
from astropy.utils import iers
from scipy.special import ndtri,ndtr
from scipy.stats import qmc
from catalogue import NET, ROOT

iers.conf.auto_download=False
GBT=EarthLocation.from_geodetic(-79.839835*u.deg,38.433121*u.deg,807.43*u.m)
C=c.value
REFERENCE=1.5e9
WIDTH=300.
N=4096
BINS=np.r_[np.arange(1105,1200,10),np.arange(1355,1900,10)]
SCANS=pd.read_csv(NET/'scans.csv')
ORBITS=pd.read_csv(ROOT/'orbits.csv')


def visits():
    for k,row in ORBITS.iterrows():
        for run,t in SCANS[SCANS.on&(SCANS.name==row['name'])].groupby('run'):
            a=t.sort_values('mjd')
            assert len(a)==3 and np.ptp(a.mjd.values)*86400<2100
            offs=SCANS[(~SCANS.on)&(SCANS.run==run)].sort_values('mjd')
            off=[]
            for mjd in a.mjd:
                near=offs[(offs.mjd>mjd)&((offs.mjd-mjd)*86400<600)]
                if len(near):off.append(int(near.index[0]))
            yield k,run,tuple(a.index),tuple(off)


@lru_cache(maxsize=128)
def time_grid(k,scans):
    m=SCANS.loc[list(scans)]
    row=ORBITS.iloc[k]
    sky=SkyCoord(row.ra*u.deg,row.dec*u.deg)
    utc=Time(m.mjd.to_numpy()[:,None]+np.array([0.,150.,300.])/86400.,
             format='mjd',scale='utc',location=GBT)
    bjd=(utc.tdb+utc.light_travel_time(sky,kind='barycentric')).jd
    # Positive correction corresponds to receiver motion toward the source.
    vcorr=sky.radial_velocity_correction(kind='barycentric',obstime=utc).to_value(u.m/u.s)
    return bjd,np.log1p(vcorr/C)


@lru_cache(maxsize=32)
def samples(k,n=N):
    row=ORBITS.iloc[k]
    r=qmc.Sobol(d=7,scramble=True,seed=692+k).random_base2(int(np.log2(n)))
    assert len(r)==n
    def draw(field,col):
        value=row[field]
        errors=np.abs([row[field+'err1'],row[field+'err2']])
        sd=np.max(np.nan_to_num(errors,nan=0.))
        if sd==0:return np.full(n,value)
        if field=='pl_orbeccen':
            lo,hi=ndtr(-value/sd),ndtr((.9-value)/sd)
            return value+sd*ndtri(lo+r[:,col]*(hi-lo))
        return value+sd*ndtri(r[:,col])
    epoch=draw('pl_tranmid',0)
    # For BJD without a time scale, allow an extra +/- 75 s for the UTC offset.
    if row.pl_tsystemref!='BJD-TDB':
        epoch=epoch+(r[:,6]-.5)*150/86400
    period=draw('pl_orbper',1)
    mass=draw('st_mass',2)
    inc=np.deg2rad(draw('pl_orbincl',3))
    ecc=draw('pl_orbeccen',4)
    if row.pl_orbeccen>0 and not np.isfinite(row.pl_orblpererr1):
        omega=r[:,5]*2*np.pi
    else:
        omega=np.deg2rad(np.nan_to_num(draw('pl_orblper',5),nan=0.))
    return tuple(x[:,None,None] for x in [epoch,period,mass,inc,ecc,omega])


def orbit(k,scans,phase=0.,flip=False,n=N):
    bjd,earth=time_grid(k,tuple(scans))
    epoch,period,mass,inc,e,omega=samples(k,n)
    if flip: omega=omega+np.pi
    mp=np.nan_to_num(ORBITS.pl_bmasse.iloc[k],nan=0.)*(M_earth.value/M_sun.value)
    # z is toward the observer. At inferior conjunction f+omega is close to pi/2.
    # Solve d(log projected separation^2)/df = 0 for the transit anomaly.
    ft=np.pi/2-omega
    for _ in range(4):
        theta=ft+omega
        si=np.sin(inc)**2
        y=e*np.sin(ft)/(1+e*np.cos(ft))
        dy=(e*np.cos(ft)+e*e)/(1+e*np.cos(ft))**2
        g=y*(1-si*np.sin(theta)**2)-.5*si*np.sin(2*theta)
        dg=dy*(1-si*np.sin(theta)**2)-y*si*np.sin(2*theta)-si*np.cos(2*theta)
        ft=ft-g/dg
    e0=np.arctan2(np.sqrt(1-e*e)*np.sin(ft),e+np.cos(ft))
    m0=e0-e*np.sin(e0)
    ma=m0+2*np.pi*((bjd[None,:,:]-epoch)/period+phase)
    E=ma.copy()
    for _ in range(7):
        E-=(E-e*np.sin(E)-ma)/(1-e*np.cos(E))
    f=np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
    scale=(2*np.pi*GM_sun.value*(mass+mp)/(period*86400))**(1/3)
    v=scale*(mass/(mass+mp))*np.sin(inc)/np.sqrt(1-e*e)*(np.cos(f+omega)+e*np.cos(omega))
    return -np.log1p(-v/C)+earth[None,:,:],earth


def tracks(logdop):
    # All outputs scale linearly with an unknown first-scan frequency.
    hz=REFERENCE*np.expm1(logdop-logdop[...,0,0][...,None,None])
    drift=(hz[...,2]-hz[...,0])/WIDTH
    start=hz[...,0]
    curve=hz[...,1]-(hz[...,0]+hz[...,2])/2
    return start,drift,curve


def support(logdop,earth):
    start,d,curv=tracks(logdop)
    sd=tracks(earth)[1]
    sense=np.sign(np.median(d[:,0]-sd[0]))
    # A supported bin must lie inside the drift search, have little curvature
    # and be clearly distinct from a transmitter fixed to the stellar system.
    def frac(factor):
        return np.mean(np.all((abs(d)*factor<=1.98)&(abs(d)*factor>=.04)&
                              (abs(curv)*factor<=3.)&((d-sd)*sense*factor>=.12),axis=1))
    return np.array([frac(mhz/1500) for mhz in BINS])


def main():
    report=[]
    for k,run,on,off in visits():
        row=ORBITS.iloc[k]
        logs,earth=orbit(k,on)
        start,d,curve=tracks(logs)
        sta=tracks(earth)[1]
        f=support(logs,earth)
        use=(f>=.5)&(len(set(off))==3)
        p16,med,p84=np.percentile(d[:,0],[16,50,84])
        record=dict(planet=row.pl_name,star=row['name'],run=run,
                    on=' '.join(map(str,on)),off=' '.join(map(str,off)),mjd=SCANS.mjd.iloc[on[0]],
                    d16=p16,d50=med,d84=p84,d_end=np.median(d[:,-1]),
                    rest_drift=sta[0],change_Hz=np.median(start[:,-1]),rest_Hz=tracks(earth)[0][-1],
                    max_curvature_Hz=np.median(np.max(abs(curve),axis=1)),
                    best_fraction=f.max(),bins=int(use.sum()),accepted=bool(use.any()),
                    bins_MHz=' '.join(map(str,BINS[use])))
        report.append(record)
    table=pd.DataFrame(report)
    table.to_csv(ROOT/'selection.csv',index=False,float_format='%.12g')
    print(table[['planet','run','d16','d50','d84','d_end','rest_drift','max_curvature_Hz','best_fraction','bins']].round(3).to_string(index=False))


if __name__=='__main__':
    main()
