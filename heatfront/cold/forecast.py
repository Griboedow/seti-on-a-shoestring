"""Optimistic lower bounds for the same grey emitter in all bands."""
import csv
from math import asin, degrees, log10, pi

import numpy as np
from astropy.constants import GM_sun, L_sun, c, h, k_B, pc, sigma_sb
from astropy.coordinates import SkyCoord

TG = 2.7255
LOS = 0.0080*L_sun.value + 4*pi*0.60*GM_sun.value/1e6 * sigma_sb.value*6300**4


def position(source_id):
    """Approximate center of the Gaia order-12 nested HEALPix cell."""
    n = 4096
    face, sub = divmod(int(source_id) >> 35, n*n)
    x, y = [sum(((sub >> (2*i+j)) & 1) << i for i in range(12)) for j in (0, 1)]
    ring = (2 + face//4)*n - x - y - 1
    nr = min(ring, 4*n-ring, n)
    if ring < n:
        z = 1 - nr**2/(3*n*n)
    elif ring > 3*n:
        z = nr**2/(3*n*n)-1
    else:
        z = (2*n - ring)*2/(3*n)
    lon = (2*(face % 4) + int(face//4 != 1) + (x-y)/nr)*45
    return lon % 360, degrees(asin(z))


def contrast(ghz, temperature):
    freq = ghz*1e9
    u = h.value*freq/k_B.value
    return (2*h.value*freq**3/c.value**2
            * (1/np.expm1(u/temperature) - 1/np.expm1(u/TG)))


def requirement(mjy, d, temp, ghz):
    area_sr = mjy * 1e-29 / contrast(ghz, temp)
    power = 4*area_sr*(d*pc.value)**2 * sigma_sb.value * (temp**4-TG**4)
    diameter = 2*np.sqrt(area_sr/pi)*180*3600/pi
    return dict(S545=contrast(545,temp)*area_sr*1e26,
                S353=contrast(353,temp)*area_sr*1e26, W=power, arcsec=diameter)


def write(name, rows):
    with open(name+".csv", "w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.8g}" if isinstance(v,float) else v for k,v in row.items()})


def forecast():
    for freq in (3, 4):
        grid = requirement(1, 1, np.linspace(5,28,23001),freq)
        for key in grid:
            assert np.all(np.diff(grid[key]) * (-1 if key=="arcsec" else 1)>0)
    rows = []
    with open("stars.csv") as f:
        for star in csv.DictReader(f):
            ra, dec = position(star["gaia"])
            meas = float(star["vlass_mJy"])
            d = float(star["distance_pc"])
            # Independent column of published radio luminosities checks units and parsing.
            assert abs(float(star["logLnu"]) - log10(4*pi*(d*pc.value)**2*meas*1e-29)) < 0.02
            cold = meas*0.5
            if star["name"] == "G 249-36":
                d, cold = 16.28, 0.50
                assert SkyCoord(ra,dec,unit="deg").separation(SkyCoord(91.3755,60.819,unit="deg")).arcmin < 1
            r = dict(name=star["name"], ra_cell=ra, dec_cell=dec, mJy=cold)
            for freq in (3,4):
                need = requirement(cold,d,5,freq)
                need["arcsec"] = requirement(cold,d,28,freq)["arcsec"]
                r.update({key+"_"+str(freq):v for key,v in need.items()})
            rows.append(r)
    assert len(rows)==51
    write("forecast",rows)
    rows=[]
    for freq in (3,4):
        for t in (5,8,10,15,20,28):
            r = requirement(0.5,16.28,t,freq)
            rows.append(dict(K=t, GHz=freq, **r, fraction=r["W"]/LOS,
                             at_one_ppm_uJy=500e-6*LOS/r["W"]))
    write("lhs",rows)


if __name__ == "__main__":
    forecast()
