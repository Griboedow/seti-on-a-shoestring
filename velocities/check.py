"""Independent ephemeris, timing, shape, and Doppler sign checks."""
import csv
import json
import sys
import requests
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
from astropy import units as u
from core import GBT, C, GM, DAY, ROOT, H1, ANCHORS, transit, receiver, anomaly
from model import frequency_ratio, ensemble, nominal, _orbital_log, _stellar_rv
from accuracy import scans, NT, DT


def horizons(t):
    file=ROOT/'earth.csv'
    if not file.exists():
        p=ROOT/'cache/horizon.txt'
        p.parent.mkdir(parents=True,exist_ok=True)
        if not p.exists():
            args=dict(format='text',COMMAND="'399'",CENTER="'@0'",MAKE_EPHEM="'YES'",
                      OBJ_DATA="'NO'",EPHEM_TYPE="'VECTORS'",VEC_TABLE="'2'",
                      REF_PLANE="'FRAME'",TIME_TYPE="'TDB'",CSV_FORMAT="'YES'",
                      OUT_UNITS="'KM-S'",VEC_CORR="'NONE'",
                      TLIST=','.join("'%.10f'"%v for v in t.tdb.jd))
            r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=args,timeout=60)
            r.raise_for_status()
            p.write_text(r.text)
        raw=p.read_text()
        assert 'Earth (399)' in raw and 'Solar System Barycenter (0)' in raw
        fields=raw.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
        values=[[row[0].strip(),*(x.strip() for x in row[2:8])] for row in csv.reader(fields)]
        pd.DataFrame(values,columns=['jd_tdb','x_km','y_km','z_km','vx_km_s','vy_km_s','vz_km_s']).to_csv(file,index=False)
    h=pd.read_csv(file)
    assert np.max(np.abs(h.jd_tdb.to_numpy()-t.tdb.jd))*DAY<1e-3
    return 1000*h.iloc[:,1:4].to_numpy(),1000*h.iloc[:,4:].to_numpy()


def toi_ephemeris():
    f=ROOT/'toi.csv'
    if not f.exists():
        query=('select toi,tid,pl_tranmid,pl_tranmiderr1,pl_orbper,pl_orbpererr1,'
               'pl_pnum,tfopwg_disp from toi where tid=283722336')
        r=requests.get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',
                       params={'format':'csv','query':query},timeout=30)
        r.raise_for_status()
        assert '1469.02' in r.text and '1469.01' in r.text
        f.write_bytes(r.content)
    return pd.read_csv(f).set_index('pl_pnum')


def main():
    save={}
    q=scans()
    ts=q.mjd.to_numpy()
    t=Time(ts,format='mjd',scale='utc',location=GBT)
    gaia=pd.read_csv(ROOT/'astrometry.csv').iloc[0]
    star=SkyCoord(ra=gaia.RA_ICRS*u.deg,dec=gaia.DE_ICRS*u.deg,
        pm_ra_cosdec=gaia.pmRA*u.mas/u.yr,pm_dec=gaia.pmDE*u.mas/u.yr,
        distance=(1e3/gaia.Plx)*u.pc,radial_velocity=gaia.RV*u.km/u.s,
        obstime=Time('J2016.0',scale='tdb'))
    bary=star.radial_velocity_correction(obstime=t).to_value(u.m/u.s)
    ratio=frequency_ratio(ts,'system')
    diff=H1*(1+bary/C-ratio)
    save['astropy_with_pm_max_abs_Hz']=float(abs(diff).max())
    assert abs(diff).max()<.01
    src=star.apply_space_motion(t).icrs.cartesian.xyz.to_value(u.m).T
    earth_pos,earth_vel=horizons(t)
    ast_p,ast_v=get_body_barycentric_posvel('earth',t)
    dg=earth_vel-ast_v.xyz.to_value(u.m/u.s).T
    dp=earth_pos-ast_p.xyz.to_value(u.m).T
    local_p,local_v=GBT.get_gcrs_posvel(t)
    path=src-earth_pos-local_p.xyz.to_value(u.m).T
    n=path/np.linalg.norm(path,axis=1)[:,None]
    earth_delta=(n*dg).sum(axis=1)
    save['DE441_vs_builtin_max_projected_velocity_m_s']=float(abs(earth_delta).max())
    save['DE441_vs_builtin_position_max_km']=float(np.linalg.norm(dp,axis=1).max()/1000)
    save['DE441_vs_builtin_max_relative_Hz']=float(abs(earth_delta-earth_delta[0]).max()*H1/C)
    save['DE441_vs_builtin_max_projected_BJD_s']=float(abs((n*dp).sum(axis=1)).max()/C)
    # First-order Doppler as a sign check, including the receiver's spin.
    vel=earth_vel+local_v.xyz.to_value(u.m/u.s).T
    vlos=(vel*n).sum(axis=1)
    corr=(ratio-1)*C
    save['simple_earth_plus_site_max_abs_difference_m_s']=float(np.max(np.abs(vlos-corr)))
    assert np.all(np.sign(vlos)==np.sign(corr)) and np.max(np.abs(vlos-corr))<10.
    save['site_rotation_projected_max_m_s']=float(np.max(np.abs((n*local_v.xyz.to_value(u.m/u.s).T).sum(axis=1))))
    bjd,_,_,perspective=receiver(ts)
    save['perspective_range_m_s']=float(np.ptp(perspective))
    save['bjd_minus_jd_utc_s']=[float(z) for z in np.quantile((bjd-ts+49999.5)*DAY,[0,1])]
    # Probe the exact sign and magnitude at a quarter and half cycle for b.
    p=nominal()
    P,Tc,inc=transit('b')
    phase=np.array([0.,.25,.5,.75,1.])
    times=Tc+P*phase
    log=_orbital_log(times,p,'b',False,False)
    speed=-C*np.expm1(-log)+_stellar_rv(times,p)
    amp=(GM*p['mass']*2*np.pi/(P*DAY))**(1/3)*np.sin(inc)
    assert np.max(abs(speed/amp+np.sin(2*np.pi*phase)))<1e-5
    save['b_toward_m_s_at_quarters']=speed.tolist()
    toi=toi_ephemeris()
    for k in ('b','c'):
        P,Tc,inc=transit(k)
        a,b,count,sd1,sd2,*_=ANCHORS[k]
        local,ds={'b':(3.092926,.000010),'c':(6.76458,.00033)}[k]
        obs,dobs={'b':(3.092920,.000011),'c':(6.765149,.000036)}[k]
        save[k+'_timing']={'P_d':P,'formal_period_sd_s':np.hypot(sd1,sd2)*DAY/count,
            'TESS_minus_Spitzer_extrapolated_min':(b-a-count*local)*1440,
            'Spitzer_extrapolated_sd_min':np.hypot(np.hypot(sd1,sd2),count*ds)*1440,
            'TESS_period_minus_linear_s':(obs-P)*DAY,'TESS_period_sd_s':dobs*DAY}
        row=toi.loc[1 if k=='b' else 2]
        ref=row.pl_tranmid-2450000.
        cycles=round((ref-a)/P)
        season=np.rint((bjd-a)/P)
        save[k+'_timing'].update(
            TOI_epoch_minus_linear_s=(ref-a-cycles*P)*DAY,
            TOI_minus_linear_during_GBT_s=np.quantile(
                (ref+(season-cycles)*row.pl_orbper-a-season*P)*DAY,[0,1]).tolist())
        if k=='b':
            t_exoclock=8694.81665
            save[k+'_timing']['ExoClock_minus_linear_s']=(t_exoclock-a-round((t_exoclock-a)/P)*P)*DAY
    # Compare the parent API under scalar, non-contiguous and 3D inputs.
    sys.path.insert(0,str(ROOT.parent))
    from velocities.model import frequency_ratio as api
    t3=ts[:,None,None]+(np.arange(NT)[None,:,None]+np.arange(9)[None,None,:]/8)*DT/DAY
    draws=ensemble(3)
    for k in ['system','star','b','c']:
        y=api(t3,k,reference_mjd=ts[0])
        assert y.shape==(48,16,9) and y[0,0,0]==1
        assert np.allclose(y[:,0,0],api(ts,k,reference_mjd=ts[0]),atol=2e-15,rtol=0.)
        x=api(t3[:2],k,reference_mjd=ts[0],draws=draws)
        assert x.shape==(3,2,16,9) and np.all(x[:,0,0,0]==1)
        assert np.isclose(y[-1,0,0],api(ts[-1],k,reference_mjd=ts[0]),atol=2e-15,rtol=0.)
    save['api_shape_verified']=[48,16,9]
    (ROOT/'checks.json').write_text(json.dumps(save,indent=2,allow_nan=False)+'\n')
    print(json.dumps(save,indent=2))


if __name__=='__main__':
    main()
