"""Sensitivity of the HD 219134 templates at the archived GBT epochs."""
import json
import numpy as np
import pandas as pd
from core import ROOT, DAY, C, H1, ANCHORS, receiver
from model import frequency_ratio, ensemble, nominal

DT=18.253611008
NT=16
DF=2.7939677238464355
BODIES=('system','star','b','c')
LABELS=['integration','scan','on_1_to_on_2','on_1_to_on_3','full_visit','from_first']


def scans():
    x=pd.read_csv(ROOT.parent/'network/scans.csv')
    sel=x[x.on & x.name.eq('HIP114622')].sort_values('mjd')
    rows=[]
    for r in sel.itertuples():
        pair=x[(x.run==r.run)&(~x.on)&(x.mjd>r.mjd)&((x.mjd-r.mjd)*DAY<600)]
        assert len(pair)==1
        for z in (r,next(pair.itertuples())):
            rows.append(dict(mjd=z.mjd,run=z.run,name=z.name,on=z.on))
    q=pd.DataFrame(rows)
    assert len(q)==48 and np.all(np.diff(q.mjd)>0)
    q['key']=['s%02d_%d'%divmod(j,6) for j in range(len(q))]
    hdr=ROOT.parent/'eight/headers.csv'
    if hdr.exists():
        z=pd.read_csv(hdr).sort_values('key')
        assert np.array_equal(q.key.values,z.key.values)
        assert np.max(np.abs(q.mjd.values-z.tstart.values))*DAY<1e-4
        assert np.all(z.tsamp==DT) and np.all(z.nt==NT) and np.allclose(z.foff*1e6,-DF)
    return q


def variants(times,body):
    def custom(**updates):
        p=nominal()
        p.update(updates)
        return frequency_ratio(times,body,draws={k:[v] for k,v in p.items()})[0]
    yield 'free_b',frequency_ratio(times,body,solution='free_b')
    yield 'no_sinusoids',frequency_ratio(times,body,solution='no_sinusoids')
    yield 'holdout',frequency_ratio(times,body,solution='holdout')
    yield 'no_outer',custom(d_K=0.,f_K=0.,h_K=0.)
    yield 'no_f',custom(f_K=0.)
    yield 'no_perspective',custom(perspective_scale=0.)
    if body!='system':
        # The 192-day PC is a stress test only. Its fitted velocity would be
        # shared by all inner sources if the orbit is physically real.
        from core import rvshape
        r=pd.read_csv(ROOT/'signals.csv').query("Class == 'PC'").iloc[0]
        t=receiver(times)[0].reshape(times.shape)
        v=r.K*rvshape(t,r.Per,r.Tc-2450000.,r.e*np.cos(r.omega),r.e*np.sin(r.omega))
        yield 'candidate_192_physical',frequency_ratio(times,body)/(1+v/C)
    if body in ('b','c'):
        row=pd.read_csv(ROOT/'toi.csv').set_index('pl_pnum').loc[1 if body=='b' else 2]
        yield 'TOI_period_epoch',custom(**{body+'_P':row.pl_orbper,body+'_Tc':row.pl_tranmid-2450000.})
        yield 'mass_Li',custom(mass=.763)
        yield 'mass_Gillon',custom(mass=.81)
        yield 'instantaneous',frequency_ratio(times,body,light_time=False)
        yield 'no_variable_relativity',frequency_ratio(times,body,relativistic=False)
        yield 'Gillon_shape_and_period',custom(b_P=3.092926,c_P=6.76458,
            c_ec=.062*np.cos(np.deg2rad(70)),c_es=.062*np.sin(np.deg2rad(70)))
        yield 'both_circular',custom(c_ec=0.,c_es=0.)


def quantiles(x):
    q=np.quantile(x,[.025,.16,.50,.84,.975],axis=0)
    return dict(zip(['p025','p16','p50','p84','p975','sigma68'],[*q,(q[3]-q[1])/2]))


def main():
    q=scans()
    epochs=q.mjd.to_numpy().reshape(8,6)
    t0=epochs[:,0]
    # The final comparison deliberately anchors both endpoints to the first ON.
    starts=np.stack([t0]*5+[np.full_like(t0,t0[0])])
    ends=np.stack([t0+DT/DAY,t0+NT*DT/DAY,epochs[:,2],epochs[:,4],
                   epochs[:,-1]+NT*DT/DAY,t0])
    t=np.stack([starts,ends])
    v=q.mjd.to_numpy()[:,None]+np.array([0,DT,DT*NT/2,DT*NT])/DAY
    records=[]
    variants_out=[]
    scan_out=[]
    info=dict(frequency_Hz=H1,channel_Hz=DF,channel_m_s=DF*C/H1,dt_s=DT,nt=NT,
              grid_rate_Hz_s=DF/(NT*DT),days=float(np.ptp(t0)),mjd_0=t0[0],cases={})
    regimes=[('nominal',ensemble(4096)),('free_b',ensemble(2048,solution='free_b')),
             ('small_e_b',ensemble(2048,b_eccentricity_sd=.01))]
    for body in BODIES:
        f=frequency_ratio(v,body)
        for i,row in enumerate(q.to_dict(orient='records')):
            scan_out.append(dict(**row,body=body,ratio_start=f[i,0],
                                 scan_rate_Hz_s=(f[i,3]-f[i,0])*H1/(NT*DT),
                                 sweep_18_s_Hz=(f[i,1]-f[i,0])*H1,
                                 mid_minus_chord_Hz=(f[i,2]-.5*(f[i,0]+f[i,3]))*H1))
        z=frequency_ratio(t,body)
        dz=z[1]/z[0]
        for label,g in variants(t,body):
            diff=H1*(g[1]/g[0]-dz)
            for i,b in enumerate(LABELS):
                variants_out.append(dict(body=body,alternative=label,interval=b,
                                         max_abs_Hz=np.max(np.abs(diff[i])),
                                         median_abs_Hz=np.median(np.abs(diff[i]))))
        for mode,draws in regimes:
            if mode=='small_e_b' and body!='b':continue
            if mode=='free_b' and body=='system':continue
            a=frequency_ratio(t,body,draws=draws)
            diff=H1*(a[:,1]/a[:,0]-dz)
            uq=quantiles(diff)
            info['cases'][mode+'_'+body]={}
            for i,label in enumerate(LABELS):
                valid=np.where((ends[i]-starts[i])>0)[0]
                sc=uq['sigma68'][i,valid]
                p=(np.abs(diff[:,i,valid])<=DF/2).mean(axis=0)
                info['cases'][mode+'_'+body][label]=dict(
                    min_sigma68_Hz=float(sc.min()),median_sigma68_Hz=float(np.median(sc)),
                    max_sigma68_Hz=float(sc.max()),median_half_channel_fraction=float(np.median(p)))
                for j in valid:
                    dt=(ends[i,j]-starts[i,j])*DAY
                    records.append(dict(body=body,uncertainty=mode,visit=j,interval=label,
                                        baseline_s=dt,shift_Hz=H1*(dz[i,j]-1),
                                        **{k+'_Hz':u[i,j] for k,u in uq.items()},
                                        sigma68_Hz_s=uq['sigma68'][i,j]/dt,
                                        within_half_channel=np.mean(abs(diff[:,i,j])<=DF/2)))
        brief=info['cases']['nominal_'+body]
        print(body,{label:round(r['median_sigma68_Hz'],6) for label,r in brief.items()},flush=True)
    pd.DataFrame(records).to_csv(ROOT/'uncertainties.csv',index=False,float_format='%.11g')
    pd.DataFrame(variants_out).to_csv(ROOT/'alternatives.csv',index=False,float_format='%.11g')
    pd.DataFrame(scan_out).to_csv(ROOT/'predictions.csv',index=False,float_format='%.16g')
    (ROOT/'accuracy.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
