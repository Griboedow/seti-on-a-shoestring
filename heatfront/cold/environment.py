"""Sensitivity of the energy requirements to additional incident starlight."""
from math import pi, sqrt

from astropy.constants import M_earth, au, sigma_sb
import numpy as np

from forecast import TG, LOS, requirement, write

rows=[]
for t in (5,8,10,15,20,28):
    for bath in (TG,3.5,4.0):
        sky = requirement(.5,16.28,t,3)
        area = sky["W"]/(sigma_sb.value*(t**4-TG**4))
        power = area * sigma_sb.value*(t**4-bath**4)
        # Exposed, absorbing spheres with four times as much emitting area
        # as projected interception area. This is a geometric scale.
        radius = sqrt(LOS/(16*pi*sigma_sb.value*(t**4-bath**4)))
        covering = area/(16*pi*radius**2)
        assert np.isclose(covering,power/LOS)
        rows.append(dict(K=t,ambient_K=bath,fraction=covering,au=radius/au.value,
                         radius_arcsec=radius/au.value/16.28,m2=area,earth_1gsm=area*.001/M_earth.value))
write("environment",rows)
