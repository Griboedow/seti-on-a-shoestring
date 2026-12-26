"""Upper envelopes for reprocessing a measured far-UV flare on two planets."""
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c,h,R_jup
from astropy.io import fits

from retrieve import ROOT,FILE

ENERGY = 10**30.3 * 1.e-7
OPTICAL = 650.e-9
MAS = u.rad.to(u.mas)
TIME = 1604.89893
A_TESS = np.pi*.05**2


def sample():
    p = pd.read_csv(ROOT.parent/'echoes/planet_delays.csv')
    return p[p.pl_name.isin(['Proxima Cen b','Proxima Cen d'])]


def tess():
    with fits.open(FILE) as f:
        assert int(f[0].header['TICID'])==388857263 and f[0].header['SECTOR']==11
        a = f[1].data
        t,cad,q = (a[k].astype(dt) for k,dt in [('TIME',float),('CADENCENO',int),('QUALITY',int)])
        pdc = a['PDCSAP_FLUX'].astype(float)
        sap,err = (a[k].astype(float) for k in ('SAP_FLUX','SAP_FLUX_ERR'))
        exposure = f[1].header['INT_TIME']*48
    use = (q==0)&np.isfinite(t)&np.isfinite(sap)&np.isfinite(err)
    nearby = use & (abs(t-TIME)<1)&(abs(t-TIME)>30/1440)
    pairs = nearby[1:]&nearby[:-1]&(np.diff(cad)==1)
    dif = np.diff(sap)[pairs]
    baseline = np.median(sap[nearby])
    scatter = 1.4826*np.median(abs(dif-np.median(dif)))/np.sqrt(2)
    window = np.isfinite(t)&np.isfinite(sap)&(abs(t-TIME)<3/1440)
    peak = use & window
    j = np.flatnonzero(window)[sap[window].argmax()]
    i = np.flatnonzero(peak)[sap[peak].argmax()] if peak.any() else None
    local = np.isfinite(t)&(abs(t-TIME)<30/1440)
    pd.DataFrame(dict(time=t[local],cadence=cad[local],quality=q[local],sap=sap[local],
                      error=err[local],pdc=pdc[local])).to_csv(ROOT/'nearby.csv',index=False,float_format='%.13g')
    return dict(seconds=exposure,samples=int(nearby.sum()),pairs=len(dif),rate=baseline,
                noise_rate=scatter,formal=np.median(err[nearby]),noise_counts=scatter*exposure,
                strongest_q=int(q[j]),strongest_cadence=int(cad[j]),strongest_time=t[j],
                strongest_fraction=sap[j]/baseline-1,pdc_fraction=pdc[j]/np.nanmedian(pdc[nearby])-1,
                peak_n=int(peak.sum()),peak_time=t[i] if i is not None else np.nan,
                peak_fraction=sap[i]/baseline-1 if i is not None else np.nan)


def lambert(alpha):
    return ((np.pi-alpha)*np.cos(alpha)+np.sin(alpha))/np.pi


def geometry(p,alpha):
    d = p.sy_dist*u.pc.to(u.m)
    a = p.pl_orbsmax*u.au.to(u.m)
    radius = p.pl_radj*R_jup.value
    direct = ENERGY*171.e-9/(h.value*c.value)/(4*np.pi*d*d)
    full = direct*(2./3)*(radius/a)**2
    delay = a*(1+np.cos(alpha))/c.value
    rho = a/d*np.sin(alpha)*MAS
    return full,delay,rho


def patch_profiles(angles):
    # Equal surface areas in (mu, azimuth), with directions toward the observer
    # and the planet separated by pi-alpha at the star.
    mu = .2+.8*(np.arange(256)+.5)/256
    phi = (np.arange(512)+.5)*2*np.pi/512
    term = (np.sqrt(1-mu**2)/mu)[:,None]*np.cos(phi)
    rows = []
    for a in angles:
        ratio = np.maximum(0.,np.sin(a)*term-np.cos(a))
        rows.append((np.mean(ratio>1e-12),np.median(ratio),np.quantile(ratio,.90)))
    return np.array(rows).T


def observability(p,stats):
    a = np.linspace(0,np.pi,180001)
    full,delay,separation = geometry(p,a)
    phase = lambert(a).clip(0,1)
    rows = []
    for diameter in (6.,8.,15.,30.,39.):
        iwa = 2*OPTICAL/diameter*MAS
        use = (delay>=10)&(separation>=iwa)
        area = np.pi*(diameter*.5)**2
        for model,illumination in [('equal',np.ones_like(a)),('center',(-np.cos(a)).clip(min=0))]:
            counts = full*area*.2*phase*illumination
            row = dict(planet=p.pl_name,pupil=diameter,model=model,iwa_mas=iwa,
                       geometry=int(use.any()),max_separation=separation.max())
            if use.any() and np.any(counts[use]>0.):
                i = np.where(use,counts,-1).argmax()
                n = counts[i]
                # Area scaling of a TESS count rate is a proxy only. Throughputs
                # and the stellar spectrum in a fluorescence band differ.
                background = stats['rate']*10*area/A_TESS
                row.update(phase=np.degrees(a[i]),delay_s=delay[i],mas=separation[i],
                           counts=n,at_tenth=n/10,required_yield=25/n,
                           max_background=max(0.,n*n/25-n),
                           leakage=(n*n/25-n)/background if n>=25 else np.nan)
            rows.append(row)
    return rows


def main():
    stats = tess()
    print(stats)
    pd.DataFrame([stats]).to_csv(ROOT/'photometry.csv',index=False,float_format='%.13g')
    angles = np.radians(np.arange(181))
    share,med,p90 = patch_profiles(angles)
    rows,plans,profiles = [],[],[]
    for p in sample().itertuples():
        full,delay,sep = geometry(p,angles)
        phase = lambert(angles)
        profiles.append(pd.DataFrame(dict(planet=p.pl_name,angle=np.degrees(angles),
            delay_s=delay,mas=sep,visible=share,equal=full*phase,center=full*phase*(-np.cos(angles)).clip(min=0),
            median=full*phase*med,p90=full*phase*p90)))
        for model,factor in [('one_photon',1.),('tenth',.1),('116nm',116/171),
                             ('energy',650/171),('twice_radius',4.),('ten_flares',10.),
                             ('all_extremes',40.*650/171)]:
            n = full*factor*A_TESS
            rows.append(dict(planet=p.pl_name,scenario=model,fluence=full*factor,
                             counts=n,scatter_units=n/stats['noise_counts'],
                             to_peak=n/(stats['strongest_fraction']*stats['seconds']*stats['rate'])))
        plans.extend(observability(p,stats))
    for file,table in [('tess_budget',pd.DataFrame(rows)),('resolved',pd.DataFrame(plans)),
                       ('geometry',pd.concat(profiles))]:
        table.to_csv(ROOT/f'{file}.csv',index=False,float_format='%.11g')
    print(pd.DataFrame(rows).query("scenario in ['one_photon','all_extremes']").to_string(index=False))
    print(pd.DataFrame(plans)[['planet','pupil','model','phase','delay_s','counts','leakage']].to_string(index=False))


if __name__ == '__main__':
    main()
