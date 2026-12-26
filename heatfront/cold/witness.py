"""Numerical comparison with explicitly emitting skies in the QL3 map."""
import csv
from math import pi

import numpy as np
from astropy.constants import pc, sigma_sb
from scipy.optimize import brentq

from forecast import TG, LOS, contrast, write
from geometry import Map


def response(m, spacing):
    _,e,n = m.samples(m.x,m.y)
    beam = m.beam(e,n)
    b = beam - beam.mean()
    w = b/(b @ b)
    grid = np.arange(-8,8,spacing)+spacing/2
    x,y = np.meshgrid(grid,grid)
    return sum(coeff*m.beam(x-i,y-j) for i,j,coeff in zip(e,n,w))


def compare():
    m = Map("ql3")
    with open("geometry.csv") as f:
        lower = {int(row["GHz"]):row for row in csv.DictReader(f)
                 if row["map"]=="ql3" and row["kind"]=="sampled"}
    tests=[]
    for spacing in (0.10,0.05):
        weight = response(m,spacing)
        darea = (spacing*pi/648000)**2
        for freq in (3,4):
            def temperature(t):
                # A warm center and cooler edges, turning off below 5 K.
                field = t*np.cbrt(weight)
                return np.where(field>=5,field,TG)
            def objective(t):
                return np.sum(contrast(freq,temperature(t))*weight)*darea*1e29 - 0.5
            opt = brentq(objective,1,27)
            field = temperature(opt)
            assert abs(objective(opt))<1e-4 and field.max() <=28
            result = dict(spacing=spacing,GHz=freq,fit_mJy=objective(opt)+0.5,
                          hot_K=field.max(),area_arcsec2=np.sum(field>TG)*spacing**2)
            result["fraction"] = (4*(16.28*pc.value)**2 * sigma_sb.value
                                  * (field**4-TG**4).sum() * darea / LOS)
            for band in (353,545):
                result[f"S{band}"] = contrast(band,field).sum()*darea*1e26
            for key in ("fraction","S353","S545"):
                assert result[key] >= float(lower[freq][key])
            tests.append(result)
    write("witness",tests)


if __name__=="__main__":
    compare()
