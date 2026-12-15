"""Fold an illustrative thermal shock through two archival Swift/XRT responses."""
import warnings
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from astropy.utils import iers
from astropy import units as u
from astropy.constants import c
from scipy.special import exp1
from scipy.stats import chi2, poisson
from retrieve import CACHE, ROOT, SETS
from wind import F0, KEV, IR, MASSES, system, D_PC

iers.conf.auto_download = False
# Gaia DR3 1005873614080407296 at J2016.0. AllWISE field object from
# the public source catalogue, found in the inspection of the outer aperture.
RA, DEC, PMRA, PMDEC = 91.37515254236, 60.81940106397, .29018906, -.78878177
FIELD = (91.39461,60.81556)
RADII = (10,15,20)
BANDS = [(30,300), (200,1000), (300,800), (400,800)]


def target_position(time):
    yr = time.jyear - 2016.
    a,b = np.radians([RA,DEC])
    earth = get_body_barycentric("earth",time).xyz.to_value(u.au)
    dx = np.dot(earth,[-np.sin(a),np.cos(a),0])
    dy = np.dot(earth,[-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)])
    return (RA+(yr*PMRA-dx/D_PC)/3600/np.cos(b),DEC+(yr*PMDEC-dy/D_PC)/3600)


def observation(obs, window):
    data, h = fits.getdata(CACHE/f"sw{obs}xpcw{window}po_cl.evt.gz","EVENTS",header=True)
    exp, header = fits.getdata(CACHE/f"sw{obs}xpc_ex.img.gz",0,header=True)
    assert not header["VIGNAPP"]
    # Confirm that the event list and the exposure product use one sky grid.
    for i,j in [(2,1),(3,2)]:
        for a,b in (("TCRVL","CRVAL"),("TCRPX","CRPIX"),("TCDLT","CDELT")):
            assert np.isclose(h[f"{a}{i}"],header[f"{b}{j}"],rtol=1e-6,atol=1e-9)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",FITSFixedWarning)
        coord = WCS(header)
    t = Time(h["DATE-OBS"])
    aim = target_position(t)
    (x,y),(xx,yy) = coord.all_world2pix([aim,FIELD],1)
    # FITS event X,Y are one-based, whereas the array indices start at zero.
    px = abs(header["CDELT1"])*3600
    q = (data["GRADE"]>=0)&(data["GRADE"]<=12)
    z = data[q]
    dx = z["X"].astype(float)-x
    dy = z["Y"].astype(float)-y
    radius = np.hypot(dx,dy)
    near = np.hypot(z["X"]-xx,z["Y"]-yy)
    off = SkyCoord(*aim,unit="deg").separation(SkyCoord(
        h["RA_PNT"],h["DEC_PNT"],unit="deg")).arcmin
    info = dict(obs=obs, year=t.datetime.year, date=h["DATE-OBS"], ra=aim[0], dec=aim[1],
        x=x, y=y, pix_arcsec=px, offaxis_arcmin=off, field_sep_arcsec=px*np.hypot(x-xx,y-yy),
        field_east=(x-xx)*px,field_north=(yy-y)*px, live_s=h["LIVETIME"], on_s=h["ONTIME"])
    points = pd.DataFrame(dict(obs=obs,year=t.datetime.year,pi=z["PI"].astype(int),grade=z["GRADE"].astype(int),
                  east=-dx*px,north=dy*px,radius_px=radius,radius_field_px=near))
    return points, exp.astype(float)*(h["LIVETIME"]/h["ONTIME"]), info


def psf_live(exp, info, radius):
    # Swift-XRT-CALDB-10 eq. 1. Integrate the PSF over the exposed sky pixels.
    params = fits.getdata(CACHE/"swxpsf20010101v006.fits","PC_PSF_COEF")
    assert all((params[f"COEF{j}"]==0).all() for j in (1,2,3))
    w,sig,rc,beta = params["COEF0"].astype(float)
    norm = np.pi*(2*w*sig**2 + (1-w)*rc**2/(beta-1))
    eef = 1 - np.pi*(2*w*sig**2*np.exp(-.5*(radius/sig)**2) +
         (1-w)*rc**2*(1+(radius/rc)**2)**(1-beta)/(beta-1)) / norm
    x,y = info["x"],info["y"]
    ix = np.arange(round(x)-radius-1, round(x)+radius+2)
    iy = np.arange(round(y)-radius-1, round(y)+radius+2)
    z = exp[np.ix_(iy-1,ix-1)]
    grid = (np.arange(12)+.5)/12-.5
    a = (ix[None,:,None,None]+grid[None,None,:,None]-x)**2
    b = (iy[:,None,None,None]+grid[None,None,None,:]-y)**2
    r2 = a+b
    weight = (w*np.exp(-r2/(2*sig**2))+(1-w)*(1+r2/rc**2)**(-beta))*(r2<=radius**2)
    weights = weight.mean(axis=(2,3))/norm
    assert abs(weights.sum()-eef)<.002
    # Compare to the older energy-dependent encircled fraction at 4.5 keV.
    old = fits.getdata(CACHE/"swxeef20010101v001.fits","EEF_4500eV_2arcmin")
    ref = np.interp(radius,old["RAD_PXL"],old["EEF"])
    return (z*weights).sum(),eef,ref


def matrix(sub, version, off):
    """Expand OGIP grouped redistribution probabilities without renormalizing QE."""
    f = CACHE/f"swxpc0to12{sub}_{version}.rmf"
    r = fits.getdata(f,"MATRIX")
    ch = fits.getdata(f,"EBOUNDS")
    assert np.array_equal(ch["CHANNEL"],np.arange(len(ch)))
    assert np.allclose(ch["E_MIN"],ch["CHANNEL"]/100.,atol=1e-5)
    arrays = np.zeros((len(r),len(ch)))
    for i,rec in enumerate(r):
        first = np.atleast_1d(rec["F_CHAN"])
        lengths = np.atleast_1d(rec["N_CHAN"])
        ng = rec["N_GRP"]
        ids = np.repeat(first[:ng]-np.r_[0,np.cumsum(lengths[:ng])[:-1]],lengths[:ng])
        ids += np.arange(len(ids))
        arrays[i,ids] = rec["MATRIX"][:len(ids)]
    assert np.all((arrays.sum(axis=1)>=0)&(arrays.sum(axis=1)<=1.0001))
    arf = fits.getdata(CACHE/f"swx{sub}_20010101v001.arf","SPECRESP")
    lo,hi = r["ENERG_LO"].astype(float), r["ENERG_HI"].astype(float)
    assert np.allclose(arf["ENERG_LO"],lo) and np.allclose(arf["ENERG_HI"],hi)
    energy = .5*(lo+hi)
    a,b,c = fits.getdata(CACHE/"swxvign20010101v001.fits",1)[0]
    vignetting = 1-(a*b**energy+c)*off**2
    assert vignetting.min()>0
    # Area in m^2. The response is zero for true energies below 0.3 keV
    # for purposes of this calculation, which uses only hard detected events.
    area = 1e-4 * arf["SPECRESP"].astype(float)*vignetting*(energy>=.3)
    return energy, hi-lo, arrays[:,300:800].sum(axis=1)*area


def time_windows(obs,win):
    # These are epoch diagnostics, not precision timing. The Swift clock
    # fine correction and low-Earth-orbit light time are negligible here.
    f = CACHE/f"sw{obs}xpcw{win}po_cl.evt.gz"
    h = fits.getheader(f,1)
    g = fits.getdata(f,"GTI")
    assert h["TIMESYS"]=="TT"
    a = np.column_stack([g["START"],g["STOP"]]).ravel()
    t = Time(h["MJDREFI"]+h["MJDREFF"]+(a+h.get("TIMEZERO",0))/86400,format="mjd",scale="tt")
    light = (get_body_barycentric("earth",t).dot(SkyCoord(RA,DEC,unit="deg").cartesian)/c).to_value(u.day)
    dt = t.tdb.jd + light - 2458357.72859
    phase = dt / .30992678
    sigma = np.hypot(.00029/.30992678,dt*4.8e-7/.30992678**2)
    rows = []
    for j in range(len(g)):
        i = 2*j
        p0,p1 = phase[i:i+2]
        factor = 1+np.cos(2*np.pi*(.5*(p0+p1)-.95))*np.sinc(p1-p0)
        rows.append(dict(obs=obs,start_utc=t.utc.isot[i],stop_utc=t.utc.isot[i+1],
                  seconds=a[i+1]-a[i],start_phase=p0%1,stop_phase=p1%1,
                  phase_sigma=sigma[i],same_phase_factor=factor))
    return rows


def collect():
    streams, positions, extracts, counts, windows = [], [], [], [], []
    for obs,_,window,sub,version in SETS:
        d,exposure,pos = observation(obs,window)
        visits = time_windows(obs,window)
        windows.extend(visits)
        visibility = np.average([v["same_phase_factor"] for v in visits],
                                weights=[v["seconds"] for v in visits])
        streams.append(d[d.radius_px<=80])
        positions.append(pos)
        energy,width,area = matrix(sub,version,pos["offaxis_arcmin"])
        for rad in RADII:
            live,eef,old = psf_live(exposure,pos,rad)
            for lo,hi in BANDS:
                band = d[(d.pi>=lo)&(d.pi<hi)]
                n = (band.radius_px<=rad).sum()
                back = ((band.radius_px>=40)&(band.radius_px<80)).sum()
                extracts.append(dict(obs=obs, year=pos["year"], radius_px=rad, lo_keV=lo/100,
                    hi_keV=hi/100, events=n, annulus_events=back, field_within_5px=(band.radius_field_px<5).sum(),
                    eef=eef, old_eef_4p5_keV=old, effective_s=live,
                    coverage=live/eef/pos["live_s"]))
            hard = d[(d.pi>=300)&(d.pi<800)&(d.radius_px<=rad)]
            for m in MASSES:
                kt = system(m)["shock_keV"]
                # Single temperature, unit Gaunt factor, no absorption.
                photon = F0*np.exp(-energy/kt)/kt/(energy*KEV)
                expectation = photon*width*area*live
                # Exploratory constant luminosity per unit temperature
                # from zero to the shock temperature (idealized cooling flow).
                flow = F0*exp1(energy/kt)/kt/(energy*KEV)*width*area*live
                inside = (energy>=3)&(energy<8)
                counts.append(dict(obs=obs,year=pos["year"],radius_px=rad,mass=m,shock_keV=kt,
                                   measured=len(hard),per_IR=expectation.sum(),core_IR=expectation[inside].sum(),
                                   same_phase_IR=expectation.sum()*visibility, cooling_IR=flow.sum()))
    pd.DataFrame(windows).to_csv(ROOT/"windows.csv",index=False,float_format="%.9g")
    pd.concat(streams).to_csv(ROOT/"events.csv",index=False,float_format="%.8g")
    pd.DataFrame(positions).to_csv(ROOT/"positions.csv",index=False,float_format="%.12g")
    pd.DataFrame(extracts).to_csv(ROOT/"apertures.csv",index=False,float_format="%.10g")
    return pd.DataFrame(counts)


def limits(d):
    keys = ["radius_px","mass","shock_keV"]
    together = d.groupby(keys,as_index=False)[["measured","per_IR","core_IR","same_phase_IR","cooling_IR"]].sum()
    together["obs"] = "combined"
    together["year"] = 0
    v = pd.concat([d,together],ignore_index=True)
    v["limit_counts"] = .5*chi2.ppf(.95,2*(v.measured+1))
    v["predicted_counts"] = 5*v.per_IR
    v["p_low"] = poisson.cdf(v.measured,v.predicted_counts)
    v["limit_ratio"] = v.limit_counts/v.per_IR
    v["limit_W"] = v.limit_ratio*IR
    v["limit_3_8_W"] = v.limit_W * (np.exp(-3/v.shock_keV)-np.exp(-8/v.shock_keV))
    v["same_phase_limit_ratio"] = v.limit_counts/v.same_phase_IR
    v["cooling_limit_ratio"] = v.limit_counts/v.cooling_IR
    # Discard response from outside the true 3-8 keV interval and reduce
    # the remaining throughput by 25% as an explicit sensitivity check.
    v["low_response_limit_ratio"] = v.limit_counts/(.75*v.core_IR)
    v.to_csv(ROOT/"limits.csv",index=False,float_format="%.10g")
    return v


if __name__=="__main__":
    v = limits(collect())
    print(v[(v.mass==.6)|((v.radius_px==20)&(v.year==0))].round(5).to_string(index=False))
