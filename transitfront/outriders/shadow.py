"""Disk-integrated photometric and velocity signatures of detached obscurers."""
from functools import lru_cache

import numpy as np
from scipy.special import roots_legendre

EPOCH = 2453988.80339
PERIOD = (2459770.4105-EPOCH)/2606
SPEED = 2*np.pi/(PERIOD*1440)
ORBIT = 8.756
IMPACT = ORBIT*np.cos(np.deg2rad(85.508))
PLANET = .1581
VSINI = 3050.
K = 201.96
RADIUS = .07
OFFSETS = np.array([.36, .45, .54])
LD = {'HARPS': (.6, .15), 'TESS': (.4, .2), 'Bakos': (.45, .13)}


def phase(time):
    p = (time-EPOCH)/PERIOD
    orbit = np.rint(p).astype(int)
    return orbit, (p-orbit)*PERIOD*1440


def contact(radius=PLANET):
    return np.arcsin(np.sqrt(((1+radius)**2-IMPACT**2)/(ORBIT**2-IMPACT**2)))/SPEED


@lru_cache(maxsize=32)
def nodes(order):
    return roots_legendre(order)


def blocked(x, y, radius, limb, order=32):
    """Integrate occulted stellar annuli and their x moment.

    This implementation is for non-central transits, z > radius. Integrating
    over the angle parameter of the radial interval suppresses endpoint errors.
    """
    separation = np.hypot(x, y)
    assert np.min(separation) > radius
    active = separation < 1+radius
    blocked_flux, moment = np.zeros_like(x), np.zeros_like(x)
    if not np.any(active):
        return blocked_flux, moment
    z = separation[active, None]
    lo = z-radius
    hi = np.minimum(z+radius, 1.)
    a, b = limb
    normalization = np.pi*(1-a/3-b/6)
    u, weights = nodes(order)
    angle = (np.pi/2)*u
    r = (lo+hi)/2+(hi-lo)*np.sin(angle)/2
    dr = weights*(hi-lo)*np.cos(angle)*np.pi/4
    beta = np.arccos(np.clip((r*r+z*z-radius*radius)/(2*r*z), -1., 1.))
    one_minus_mu = 1.-np.sqrt(np.maximum(0., 1.-r*r))
    intensity = 1-a*one_minus_mu-b*one_minus_mu**2
    measure = intensity*r*dr/normalization
    blocked_flux[active] = np.sum(2*beta*measure, axis=1)
    moment[active] = np.sum(2*r*np.sin(beta)*measure, axis=1)*x[active]/separation[active]
    return blocked_flux, moment


def template(dt, band, exposure, offset=0., radius=PLANET, limb=None, order=7, radial=32):
    """A positive offset moves the shadow ahead of the planet."""
    u, weight = nodes(order)
    phi = (dt[:, None]+.5*exposure*u)*SPEED+offset/ORBIT
    x = ORBIT*np.sin(phi)
    y = IMPACT*np.cos(phi)
    dp, mx = blocked(x, y, radius, LD[band] if limb is None else limb, radial)
    signal = -VSINI*mx if band == 'HARPS' else -dp
    return (signal @ weight)/2


def screens(dt, band, exposure, **kwargs):
    return np.stack([np.column_stack([template(dt, band, exposure, side*d, RADIUS, **kwargs)
                                       for side in [1., -1.]]) for d in OFFSETS], axis=1)
