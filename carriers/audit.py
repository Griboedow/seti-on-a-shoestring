"""Audit the vetoed lines and two-visit near misses using independent scans."""
import json
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord

from catalogue import ROOT
from ephemeris import REFERENCE, SCANS
from archive import Archive, nearest
from search import ACTIVE, Templates, slope_ok


def example(archive,primary):
    """Can a single measured L1 frequency predict three independent lines?"""
    examples=[]
    allsky=SkyCoord(SCANS.ra_deg.to_numpy()*u.deg,SCANS.dec_deg.to_numpy()*u.deg)
    for visit,tracks in primary.groupby('visit'):
        t=Templates(ACTIVE.loc[visit])
        a=tracks.copy()
        if visit==19:
            a=a[abs(a.hz1-1575.42e6)<5000].copy()
        r=a.loc[a[['snr1','snr2','snr3']].min(axis=1).idxmax()]
        f=np.array([r.hz1,r.hz2,r.hz3])
        times=SCANS.mjd.iloc[list(t.on+t.off)].values
        sec=(times-times[0])*86400
        fit=f[0]+np.vander(sec,3)@np.linalg.solve(np.vander(sec[:3]),f-f[0])
        for j,scan in enumerate(t.on+t.off):
            h=archive.scan(scan)
            y=np.argmin(abs(h.f-fit[j]))
            info=dict(visit=int(visit),planet=r.planet,scan=scan,name=SCANS.name.iloc[scan],
                      role='ON' if j<3 else 'OFF',elapsed_s=sec[j],
                      separation_deg=allsky[t.on[0]].separation(allsky[scan]).deg,
                      start_Hz=h.f[y],pred_Hz=fit[j],residual_Hz=h.f[y]-fit[j],
                      drift=h.d[y],snr=h.sn[y])
            if visit==19:
                # L1 and L5 have a documented frequency ratio of 154 to 115.
                # Two other strong lines are close to 114 and 116 times f0.
                for n in [114,115,116]:
                    expected=h.f[y]*n/154
                    idx=np.argmin(abs(h.f-expected))
                    info[f'line_{n}_Hz']=h.f[idx]
                    info[f'err_{n}_Hz']=h.f[idx]-expected
                    info[f'snr_{n}']=h.sn[idx]
            examples.append(info)
    return pd.DataFrame(examples).sort_values(['visit','elapsed_s'])


def timing(t,rows,off):
    """Test OFF hits against the actual orbit fits and local measured curvature."""
    assert len(rows)
    times=SCANS.mjd.iloc[list(t.on+t.off)].values
    sec=(times-times[0])*86400
    weights=np.vander(sec[3:])@np.linalg.inv(np.vander(sec[:3]))
    checks=[]
    for r in rows.itertuples():
        f=np.array([r.hz1,r.hz2,r.hz3])
        d=np.array([r.rate1,r.rate2,r.rate3])
        ix,scale=t.start(f[0],d[0])
        for j in [1,2]:
            ok=abs(f[j]-f[0]-t.shift[ix,j]*scale[ix])<=15.
            ok&=slope_ok(t.drift[ix,j]*scale[ix],d[j])
            ix=ix[ok]
        assert len(ix)==r.draws
        pred=scale[ix,None]*(REFERENCE+t.shift[ix,3:])
        residual=np.array([nearest(o.full,pred[:,i]) for i,o in enumerate(off)])
        # A much narrower, moving test independent of the broad fixed veto.
        obsquad=f[0]+weights@(f-f[0])
        obsactual=np.array([nearest(o.full,x) for o,x in zip(off,obsquad)])
        obsplus=np.array([nearest(o.full,x+250) for o,x in zip(off,obsquad)])
        obsminus=np.array([nearest(o.full,x-250) for o,x in zip(off,obsquad)])
        checks.append(dict(planet=r.planet,row1=int(r.row1),first_Hz=r.hz1,n_models=len(ix),
            any_prediction_30=bool(np.min(residual)<=30),
            all_predictions_30=bool(np.max(np.min(residual,axis=0))<=30),
            n_quad_15=int(np.sum(obsactual<=15)),n_plus_15=int(np.sum(obsplus<=15)),
            n_minus_15=int(np.sum(obsminus<=15)),quad_min_Hz=float(obsactual.min()),
            quad_max_Hz=float(obsactual.max()),fixed_gap_Hz=r.gap_Hz))
    return checks


def phase_check(freq,spacing):
    # Descriptive, after seeing the bands. Fit a common residue using
    # alternate frequencies and check the rest against it.
    f=np.sort(freq)
    train=f[::2]
    phase=np.angle(np.mean(np.exp(2j*np.pi*train/spacing)))*spacing/(2*np.pi)%spacing
    def distance(x):
        return abs((x-phase+spacing/2)%spacing-spacing/2)
    validate=f[1::2]
    return dict(lines=len(f),spacing_Hz=spacing,offset_Hz=phase,heldout=len(validate),
                within15=int(np.sum(distance(validate)<=15)),
                shifted_within15=int(np.sum(distance(validate+spacing/4)<=15)))


def other_scans(archive,pairs):
    """Occupancy is a receiver-frame diagnostic, not a phase-folded detection."""
    s=pairs.copy()
    f=s[['hz1','hz2']].bfill(axis=1).iloc[:,0].to_numpy()
    near=np.zeros(len(f),int)
    cntrl=np.zeros((2,len(f)),int)
    total=np.zeros(len(f),int)
    for scan in SCANS[~SCANS.on].itertuples():
        allowed=s.run.values!=scan.run
        freq=np.sort(archive.f[scan.start:scan.stop]).astype(float)
        total+=allowed
        near+=allowed&(nearest(freq,f)<=600)
        for i,shift in enumerate([-5.e6,5.e6]):
            cntrl[i]+=allowed&(nearest(freq,f+shift)<=600)
    s['anchor_Hz']=f
    s['unrelated_OFF']=total
    s['off_600']=near
    s['off_minus5MHz']=cntrl[0]
    s['off_plus5MHz']=cntrl[1]
    return s


def main():
    archive=Archive()
    data=pd.read_csv(ROOT/'associations.csv')
    primary=data[data.trial=='primary']
    assert not primary.passed.any()
    pair=data[data.passed&data.trial.str.startswith('pair')].copy()
    output=[]
    for visit,tracks in primary.groupby('visit'):
        t=Templates(ACTIVE.loc[visit])
        off=[archive.scan(i) for i in t.off]
        output.extend(timing(t,tracks,off))
    audit=pd.DataFrame(output)
    audit.to_csv(ROOT/'moving_veto.csv',index=False,float_format='%.10g')
    ex=example(archive,primary)
    ex.to_csv(ROOT/'examples.csv',index=False,float_format='%.14g')
    hd=primary[primary.visit==19]
    l1=hd.loc[hd.hz1.between(1570e6,1580e6),'hz1'].values
    l5=hd.loc[hd.hz1.between(1170e6,1185e6),'hz1'].values
    summary=dict(total_primary_triples=len(audit),any_prediction_30=int(audit.any_prediction_30.sum()),
                 all_predictions_30=int(audit.all_predictions_30.sum()),
                 cross_band_max_Hz=float(ex[['err_114_Hz','err_115_Hz','err_116_Hz']].abs().max().max()),
                 fixed_max=int(audit.fixed_gap_Hz.max()),
                 L1=phase_check(l1,1000.),L5=phase_check(l5,500.))
    for j in ['n_quad_15','n_plus_15','n_minus_15']:
        summary[j]=[int((audit[j]==i).sum()) for i in range(4)]
    ctrl=other_scans(archive,pair)
    cols=['planet','run','trial','row1','row2','row3','draws','gap_Hz','anchor_Hz',
          'absent_nearest_Hz','unrelated_OFF','off_600','off_minus5MHz','off_plus5MHz']
    ctrl[cols].to_csv(ROOT/'two_visits.csv',index=False,float_format='%.12g')
    for visit,g in ctrl.groupby('visit'):
        summary['pairs_'+str(visit)]=dict(n=len(g),low_Hz=g.anchor_Hz.min(),high_Hz=g.anchor_Hz.max(),
            median_other_OFF=np.median(g.off_600),min_other_OFF=int(g.off_600.min()),
            median_low_control=np.median(g.off_minus5MHz),median_high_control=np.median(g.off_plus5MHz),
            missing_visit_min_Hz=g.absent_nearest_Hz.min())
    summary['HD97658_fractional_grid']=phase_check(ctrl[ctrl.visit==20].anchor_Hz.values,100.)
    (ROOT/'audit.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
