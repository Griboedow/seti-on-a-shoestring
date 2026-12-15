"""Compare DR4 observation times with the K2 dips, then quantify dilution and power."""
from download import ROOT,SCR,IDS,get,hashlib
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.io import fits

FB=1/(1+10**(.4*(12.705944-9.581965)))
E=pd.read_csv(ROOT.parent/'smear'/'events.csv')
T0=3156.43486783
T1=3244.45520653
D=T1-T0
TRIALS=20000

def phot(k):
    path=get(k)
    with fits.open(path) as f:
        d=f[1].data
        assert np.all(d['source_id']==int(IDS[k]))
        a=pd.DataFrame({name:np.asarray(d[name]).astype(float) for name in ['g_n_obs','g_obs_time','g_flux','g_flux_error','transit_proc_flags']})
        a['transit_id']=d['transit_id'].astype(np.int64)
    a=a[np.isfinite(a.g_obs_time+a.g_flux+a.g_flux_error)&(a.g_n_obs>=8)&(a.g_flux>0)&(a.g_flux_error>0)].copy()
    a['bkjd']=Time(a.g_obs_time.to_numpy()+2455197.5,scale='tcb',format='jd').tdb.jd-2454833
    a=a.sort_values('bkjd').reset_index(drop=True)
    med=a.g_flux.median()
    a['deficit_ppm']=(1-a.g_flux/med)*1.e6
    a['unc_ppm']=a.g_flux_error/med*1.e6
    sigma=1.4826*a.deficit_ppm.abs().median()
    a['threshold_ppm']=3.5*np.maximum(sigma,a.unc_ppm)
    a['faint']=a.deficit_ppm>a.threshold_ppm
    a['bright']=a.deficit_ppm< -a.threshold_ppm
    a['during_K2']=a.bkjd.between(T0,T1)
    dist=abs(a.bkjd.to_numpy()[:,None]-E.bkjd.to_numpy())*24-E.duration_hours.to_numpy()/2
    a['edge_hours']=dist.min(axis=1)
    a['nearest_event']=np.argmin(dist,axis=1)+1
    a['star']=k
    a['group']=(a.bkjd.diff()>1).cumsum()
    info=dict(star=k,source_id=IDS[k],sha256=hashlib.sha256(path.read_bytes()).hexdigest(),visits=len(a),
              groups=a.group.nunique(),k2=int(a.during_K2.sum()),inside=int((a.edge_hours<=0).sum()),
              nearest_edge_hours=a.edge_hours.min(),median_error_ppm=a.unc_ppm.median(),scatter_ppm=sigma,
              deepest_ppm=a.deficit_ppm.max(),faint=int(a.faint.sum()),bright=int(a.bright.sum()))
    ft=a.bkjd[a.faint].to_numpy()
    info['pairs']=np.count_nonzero(np.triu(abs(ft[:,None]-ft)*24<8,k=1))
    return a,info

def sensitivity(a,k):
    rng=np.random.default_rng(625421+int(k=='B'))
    t=a.bkjd.to_numpy()
    groups=a.group.to_numpy()
    hours=rng.uniform(0,D,size=(TRIALS,a.group.nunique()))[:,groups]
    phases=(hours+(t-a.groupby('group').bkjd.transform('min').to_numpy()))%D+T0
    template=np.zeros_like(phases)
    for r in E.itertuples():
        template+=r.depth_ppm*(abs(phases-r.bkjd)<=r.duration_hours/48)
    count=(template>0).sum(axis=1)
    rows=[]
    for mult in [1.,3.]:
        loss=template*mult/(FB if k=='B' else 1-FB)
        prev=a.deficit_ppm.to_numpy()
        new=prev+(1-prev/1.e6)*loss
        flags=new>a.threshold_ppm.to_numpy()
        added=flags&~a.faint.to_numpy()
        rows.append(dict(star=k,scale=mult,runs=TRIALS,mean_epochs=count.mean(),none=int((count==0).sum()),
                         p_no_overlap=(count==0).mean(),mean_added=added.sum(axis=1).mean(),
                         any_added=int(added.any(axis=1).sum()),p_any_added=added.any(axis=1).mean(),
                         two_added=int((added.sum(axis=1)>=2).sum())))
    return rows

if __name__=='__main__':
    data,meta,sim={},[],[]
    for k in IDS:
        data[k],q=phot(k)
        meta.append(q)
        sim.extend(sensitivity(data[k],k))
    for k,other in [('A','B'),('B','A')]:
        a,b=data[k],data[other]
        sep=abs(a.bkjd.to_numpy()[:,None]-b.bkjd.to_numpy())*86400
        a['other_dt_s']=sep.min(axis=1)
        a['other_ppm']=np.where(a.other_dt_s<120,b.deficit_ppm.to_numpy()[sep.argmin(axis=1)],np.nan)
    tab=pd.DataFrame(meta)
    sims=pd.DataFrame(sim)
    print(tab.drop(columns=['sha256','source_id']).round(4).to_string(index=False))
    print(sims.round(5).to_string(index=False))
    visits=pd.concat(data.values(),ignore_index=True)
    print(visits.query('faint')[['star','bkjd','deficit_ppm','threshold_ppm','other_ppm']].to_string(index=False))
    visits.to_csv(ROOT/'visits.csv',index=False,float_format='%.14g')
    tab.to_csv(ROOT/'summary.csv',index=False,float_format='%.12g')
    sims.to_csv(ROOT/'injections.csv',index=False,float_format='%.10g')
