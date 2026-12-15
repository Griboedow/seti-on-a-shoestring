"""Check the pointing and time corrections independently of the FITS velocity fields."""
from carmenes_fetch import *
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
from astropy.io import fits
import numpy as np,io
import astropy.units as u
iers.conf.auto_download=False
STAR=pd.read_csv(ROOT.parent/'doppler'/'orbits.csv').set_index('pl_name').loc['K2-18 b']
LOC=EarthLocation.from_geodetic(-2.54625*u.deg,37.2236*u.deg,2168*u.m)

def metadata():
    rows=[]
    with zipfile.ZipFile(ARCHIVE) as z:
        for obj in z.infolist():
            assert obj.filename.endswith('vis_A.fits') and obj.file_size<20e6
            with z.open(obj) as hdu: h=fits.getheader(io.BytesIO(hdu.read()))
            assert h['OBJECT']==NAME
            assert np.isclose(h['CAHA TEL GEOLAT'],LOC.lat.deg,atol=.001)
            assert np.isclose(h['CAHA TEL GEOLON'],LOC.lon.deg,atol=.001)
            sec=h['EXPTIME']
            mid=h.get('CARACAL TMEAN',np.nan)
            use=0.<mid<sec
            sn=[v for k,v in h.items() if k.startswith('CARACAL FOX SNR ') and int(k.split()[-1])<=28]
            rows.append(dict(file=obj.filename,mjd=h['MJD-OBS'],exptime=sec,midpoint_s=mid if use else sec/2,
                weighted=use,snr=np.nanmedian(sn),ra=h.get('RA'),dec=h.get('DEC'),header_berv=h.get('CARACAL BERV'),
                header_bjd=h.get('CARACAL BJD',np.nan)+2400000.,drift_m_s=h.get('CARACAL DRIFT FP RV')))
    d=pd.DataFrame(rows).sort_values('mjd').reset_index(drop=True)
    time=Time(d.mjd.values+d.midpoint_s.values/86400.,format='mjd',scale='utc',location=LOC)
    # Propagate the catalogue J2000 position linearly for this small proper motion.
    dt=time.jyear-2000.
    target=SkyCoord((STAR.ra+dt*STAR.sy_pmra/3.6e6/np.cos(np.deg2rad(STAR.dec)))*u.deg,
                    (STAR.dec+dt*STAR.sy_pmdec/3.6e6)*u.deg)
    d['bjd']=(time.tdb+time.light_travel_time(target)).jd
    d['berv']=target.radial_velocity_correction(obstime=time).to_value(u.km/u.s)
    d['night']=np.floor(d.mjd-.5).astype(int)
    tab=pd.read_csv(VELOCITY)
    delta=86400.*(d.bjd.to_numpy()[:,None]-tab.BJD.to_numpy()[None,:])
    ix=np.argmin(abs(delta),axis=1)
    diff=delta[np.arange(len(ix)),ix]
    matched=abs(diff)<60.
    d['table_row']=np.where(matched,ix,-1)
    d['time_residual_s']=np.where(matched,diff,np.nan)
    d['berv_residual_m_s']=np.where(matched,(d.berv.to_numpy()-tab.BERV.to_numpy()[ix])*1000.,np.nan)
    d['resolution']=94600.
    return d

if __name__=='__main__':
    d=metadata()
    print(len(d),d.night.nunique(),d.weighted.sum(),(d.table_row>=0).sum(),(d.ra==0).sum())
    print(d[['exptime','snr','berv','time_residual_s','berv_residual_m_s','drift_m_s']].describe().round(4).to_string())
    print(d[d.table_row<0][['file','exptime','snr']].to_string(index=False))
    d.to_csv(ROOT/'carmenes_timing.csv',index=False)
