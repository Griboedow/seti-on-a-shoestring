"""Velocity and observer conventions for the HD 219134 templates."""
import numpy as np
from astropy.constants import c, GM_sun, pc
from astropy.coordinates import SkyCoord, EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u
from functools import lru_cache
import csv
from pathlib import Path

ROOT=Path(__file__).resolve().parent
iers.conf.auto_download=False
C=c.value
GM=GM_sun.value
GBT=EarthLocation.from_geocentric(882589.638,-4924872.319,3943729.355,unit=u.m)
H1=1420405750.
DAY=86400.
YEAR=365.25*DAY
# Time is BJD_TDB - 2450000 d in internal Keplerian routines.
# Transit anchors from Spitzer (Gillon 2017) and TESS (Seager 2021).
ANCHORS={'b':(7126.69913,8765.95501,530,.00087,.00047,85.05,.09),
         'c':(7474.04591,8766.16927,191,.00088,.00069,87.28,.10)}
MASS=.779
MASS_SD=np.hypot(.015,.006)


def transit(body):
    t1,t2,k,_,_,inc,_=ANCHORS[body]
    return (t2-t1)/k,t1,np.deg2rad(inc)


@lru_cache(maxsize=8)
def _receiver(data):
    mjd=np.frombuffer(data,dtype=np.float64)
    t=Time(mjd,format='mjd',scale='utc',location=GBT)
    with (ROOT/'astrometry.csv').open() as f:
        row=next(csv.DictReader(f))
    ra,dec=np.deg2rad([float(row['RA_ICRS']),float(row['DE_ICRS'])])
    e0=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
    ex=np.array([-np.sin(ra),np.cos(ra),0.])
    ey=np.cross(e0,ex)
    mas_rad=np.deg2rad(1./3.6e6)
    d=1000./float(row['Plx'])*pc.value
    vt=d*mas_rad/YEAR*(float(row['pmRA'])*ex+float(row['pmDE'])*ey)
    vr=1000.*float(row['RV'])
    v=vt+vr*e0
    dt=(t.tdb.jyear-2016.)*YEAR
    source=e0*d+dt[:,None]*v
    # Propagate the direction once, then provide static coordinates at each time.
    # This avoids a second proper-motion term inside the Astropy correction.
    coord=SkyCoord(x=source[:,0]*u.m,y=source[:,1]*u.m,z=source[:,2]*u.m,
                   representation_type='cartesian',frame='icrs')
    obs=t.light_travel_time(coord,kind='barycentric')
    bjd=(t.tdb.jd1-2450000.)+t.tdb.jd2+obs.to_value(u.d)
    correction=coord.radial_velocity_correction(kind='barycentric',obstime=t).to_value(u.m/u.s)
    earth=get_body_barycentric('earth',t).xyz.to_value(u.m).T
    local=GBT.get_gcrs_posvel(t)[0].xyz.to_value(u.m).T
    path=source-earth-local
    n=path/np.linalg.norm(path,axis=1)[:,None]
    # Remove constant radial motion, keep perspective acceleration and annual
    # parallax acting on the large transverse space velocity of the source.
    dv=(n-e0)@v
    return bjd,np.log1p(correction/C)-np.log1p(dv/(C+vr)),correction,dv


def receiver(mjd_utc):
    x=np.ascontiguousarray(mjd_utc,dtype=np.float64)
    if not np.all(np.isfinite(x)):raise ValueError('Times must be finite MJD UTC values')
    return _receiver(x.tobytes())


def anomaly(t,period,t0,ec,es,inc=np.pi/2):
    """Solve the Kepler ellipse, with the time origin at inferior conjunction.

    ec and es are e cos(omega) and e sin(omega). Positive z points toward
    the observer for the planet. Positive stellar RV is receding.
    """
    e=np.hypot(ec,es)
    w=np.arctan2(es,ec)
    f0=np.pi/2-w
    si2=np.sin(inc)**2
    for _ in range(3):
        q=f0+w
        f0=np.pi/2-w-.5*np.arcsin(2*e*np.sin(f0)*(1/si2-np.sin(q)**2)/(1+e*np.cos(f0)))
    sq=np.sqrt(1-e*e)
    E0=np.arctan2(sq*np.sin(f0),e+np.cos(f0))
    M=E0-e*np.sin(E0)+2*np.pi*(t-t0)/period
    M=(M+np.pi)%(2*np.pi)-np.pi
    E=M.copy()
    for _ in range(6):
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=np.arctan2(sq*np.sin(E),np.cos(E)-e)
    return f+w,e,1-e*np.cos(E),f0+w,1-e*np.cos(E0)


def rvshape(t,period,t0,ec,es,inc=np.pi/2):
    return np.cos(anomaly(t,period,t0,ec,es,inc)[0])+ec
