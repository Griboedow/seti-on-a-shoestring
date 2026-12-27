"""Sky offsets relative to the moving star and deprojected disk radius."""
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

# Gaia DR3 3946438125929224320, ICRS median epoch J2016.0
RA, DEC = 184.77628126563, 16.54763427596
PM = np.array([-174.68330451425,-149.02130663170]) / 1000
PAR = 36.403792145 / 1000
DIST = 27.47
PA, INC = np.deg2rad([153.2,19.3])
FWHM = 8.0
RING = 118.07
T0 = Time('2023-06-15',scale='utc').mjd


def motion(mjd):
    t = Time(mjd,format='mjd',scale='utc')
    r,d = np.deg2rad([RA,DEC])
    axes = np.array([[-np.sin(r),np.cos(r),0.],
                     [-np.cos(r)*np.sin(d),-np.sin(r)*np.sin(d),np.cos(d)]])
    earth = get_body_barycentric('earth',t).xyz.to_value('au').T
    return (np.asarray(t.tdb.jyear)[...,None]-2016)*PM-PAR*(earth@axes.T)


def position(mjd):
    return np.array([-1.7,-3.2])+motion(T0)-motion(mjd)


def radius(e,n):
    major = e*np.sin(PA)+n*np.cos(PA)
    minor = e*np.cos(PA)-n*np.sin(PA)
    return DIST*np.hypot(major,minor/np.cos(INC))


def profile(r,center=RING,width=FWHM):
    return np.exp(-4*np.log(2)*((r-center)/width)**2)
