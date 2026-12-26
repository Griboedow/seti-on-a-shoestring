"""Sky-averaged response of the fitted amplitude to a uniform thermal shell."""
import csv
from math import pi

import numpy as np
from astropy.constants import au, sigma_sb
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

from forecast import TG,LOS,requirement,write
from geometry import Map


def maps():
    with open("beams.csv") as f:
        return [{k:(float(v) if k!="name" else v) for k,v in row.items()} for row in csv.DictReader(f)]


def save():
    configs = []
    for name in ("ql1","ql2","ql3","ql4"):
        m = Map(name)
        config = dict(name=name,x=m.x-np.rint(m.x),y=m.y-np.rint(m.y),major=m.maj,minor=m.min,
                      pa=m.pa,xx=m.pix[0,0],xy=m.pix[0,1],yx=m.pix[1,0],yy=m.pix[1,1],
                      width=max(m.dy))
        configs.append(config)
    with open("beams.csv","w") as f:
        w=csv.DictWriter(f,fieldnames=configs[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(configs)


def radial(cfg,mult):
    width=int(cfg["width"])
    y,x=(i.ravel() for i in np.mgrid[-width:width+1,-width:width+1])
    east=cfg["xx"]*(x-cfg["x"])+cfg["xy"]*(y-cfg["y"])
    north=cfg["yx"]*(x-cfg["x"])+cfg["yy"]*(y-cfg["y"])
    si,co = np.sin(cfg["pa"]),np.cos(cfg["pa"])
    def beam(e,n):
        return np.exp(-4*np.log(2)*(((e*si+n*co)/cfg["major"])**2
                                    + ((e*co-n*si)/cfg["minor"])**2))
    peak=beam(east,north)
    w=peak-peak.mean()
    w/=w@w
    assert abs(w@peak-1)<1e-10
    phi=np.arange(64*mult)*2*pi/(64*mult)
    radii=np.linspace(0,24,1200*mult+1)
    response=[]
    for group in np.array_split(radii,50*mult):
        e=group[:,None]*np.cos(phi)
        n=group[:,None]*np.sin(phi)
        point=beam(e[:,:,None]-east,n[:,:,None]-north)@w
        response.extend(point.mean(axis=1))
    return CubicSpline(radii,response,extrapolate=False)


def calculate(cfg,mult):
    response=radial(cfg,mult)
    nodes,weights=roots_legendre(128*mult)
    scale=np.sqrt(1-((nodes+1)*.5)**2)
    temp=np.linspace(5,28,2300*mult+1)
    rows=[]
    for bath in (TG,3.5,4.0):
        radius=np.sqrt(LOS/(16*pi*sigma_sb.value*(temp**4-bath**4)))/au.value/16.28
        projected=response(radius[:,None]*scale)@(weights/2)
        assert np.all(np.isfinite(projected))
        for freq in (3,4):
            power=requirement(.5,16.28,temp,freq)["W"]*(temp**4-bath**4)/(temp**4-TG**4)
            # Peak mJy for a formal unit intercept fraction, ignoring self-obscuration.
            peak=.5*LOS*projected/power
            i=np.argmax(peak)
            assert peak[i]>0
            rows.append(dict(map=cfg["name"],Kbg=bath,GHz=freq,optimal_K=temp[i],
                             radius_arcsec=radius[i],peak_per_f=peak[i],required=.5/peak[i],
                             sparse_uJy=.1*peak[i],coupling=projected[i],
                             coupling5=projected[0],coupling28=projected[-1]))
    return rows


if __name__=="__main__":
    import sys
    if "--maps" in sys.argv:
        save()
    output=[]
    for cfg in maps():
        a,b = [calculate(cfg,m) for m in (1,2)]
        for x,y in zip(a,b):
            y["change"]=abs(x["required"]/y["required"]-1)
            assert y["change"] < 1e-4
        output.extend(b)
    write("shell",output)
