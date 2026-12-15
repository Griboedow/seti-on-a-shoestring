"""Numerical cross-checks for geometry, pulse selection and permutation signs."""
import json
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy import units as u
from metadata import ROOT
from predict import delay,direction,PC_DAY
from detect import valid,floors,search,SERIES
from inference import permute


def checks():
    p=np.array([[10.,0.,0.],[0.,10.,0.],[-10.,0.,0.]])
    n=np.tile([1.,0.,0.],(3,1))
    delays,curv=delay(p,n,np.full(3,1e9))
    assert np.allclose((delays-curv)/PC_DAY,[0.,10.,20.],atol=1e-10)
    tab=pd.read_csv(ROOT/'forecast.csv')
    clocks=pd.read_csv(ROOT/'clocks.csv')
    q=tab.merge(clocks.add_prefix('clock_'),left_on='grb_burst',right_on='clock_burst',validate='many_to_one')
    stars=SkyCoord(ra=q.ra.to_numpy()*u.deg,dec=q.dec.to_numpy()*u.deg,
        pm_ra_cosdec=q.pmra.to_numpy()*u.mas/u.yr,pm_dec=q.pmdec.to_numpy()*u.mas/u.yr,
        distance=q.pc.to_numpy()*u.pc,radial_velocity=q.radial_velocity.fillna(0.).to_numpy()*u.km/u.s,
        obstime=Time('J2016.0',scale='tdb'))
    dates=Time(q.tc.to_numpy()+2457000.,format='jd',scale='tdb')
    moved=stars.apply_space_motion(dates)
    delta=direction(q.clock_ra,q.clock_dec)
    lag,_=delay(moved.cartesian.xyz.to_value(u.pc).T,delta,q.clock_distance_pc.to_numpy())
    error=86400.*(lag-q.delay_d.to_numpy())
    # ERFA's catalog-velocity convention includes second-order effects for
    # large transverse or radial speeds. Compare to actual timing uncertainty.
    relative=abs(error)/(86400.*q.sigma_d.to_numpy())
    assert relative.max()<.01
    x=q[q.role=='discovery']
    info=dict(aligned_quadrature_antipodal_delay_pc=((delays-curv)/PC_DAY).tolist(),
              max_astropy_difference_over_timing_sigma=float(relative.max()),
              max_astropy_propagation_difference_s=float(np.max(abs(error))),
              median_astropy_propagation_difference_s=float(np.median(abs(error))),
              median_20uas_shift_hours=float((x.delay_d*.020/x.px*24).median()),
              median_zero_point_effect_hours=float((x.delay_d*abs(x.zp)/x.parallax*24).median()),
              median_fractional_parallax_error=float((x.epx/x.px).median()))
    assert not tab.duplicated(['TICID','sector']).any()
    assert not tab.duplicated(['source_id','grb_burst']).any()
    mindiff=1e9
    for _,g in tab.groupby('source_id'):
        if len(g)<2:continue
        f=g.sort_values('tc')
        assert (f.start.to_numpy()[1:]>f.end.to_numpy()[:-1]).all()
        mindiff=min(mindiff,float(np.diff(f.tc).min()))
    assert mindiff>=30.
    info.update(min_same_star_separation_days=mindiff)
    n=150
    d={'time':np.arange(n)*120/86400,'flag':np.zeros(n,int),'cad':np.arange(n)}
    rng=np.random.default_rng(42)
    for k in SERIES:d[k]=rng.normal(0,1e-3,n)
    for k in ['pdc','sap']:
        d['e'+k]=np.full(n,.001)
        d[k][49:52]+=.01
        d[k][80]-=.15
        d[k][108:113]-=.012
    ok=valid(d,0,1)
    a=search(d,ok,floors(d,ok))
    assert a[1][0,0]==50 and a[-1][0,0]==110
    d['background'][49:52]+=.05
    v=search(d,ok,floors(d,ok))
    assert v[1][0,0]!=50
    info['synthetic_detector_checks']='both signs recovered, single-bin and simultaneous background excursions rejected'
    synthetic=np.array([1.,2.,3.])
    res,_=permute(synthetic,synthetic,np.full(3,.1),[np.arange(3)],draws=10000)
    assert abs(res['upper_tail']-1./6)<.015
    info['toy_3_star_identity_p']=res['upper_tail']
    (ROOT/'checks.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
    print(info)


if __name__=='__main__':checks()
