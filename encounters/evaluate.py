"""Evaluate the frozen double tail and descriptive controls."""
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import hypergeom
from astrometry import SCR,HERE
from geometry import unit,reference_vectors,lightcone,impact,cut,samples
from design import thresholds,blocks,exact,control_features

def load():
    stars=pd.read_parquet(SCR/'stars.parquet')
    phot=pd.read_parquet(SCR/'wise.parquet')
    chosen=pd.read_parquet(SCR/'chosen.parquet')
    assert stars.source_id.equals(phot.source_id)
    return stars,phot,chosen

def test(groups,past,hit,name):
    out={'test':name,'past_n':int(past.sum()),'future_n':int((~past).sum()),
         'past_hits':int(np.sum(hit&past)),'future_hits':int(np.sum(hit&~past))}
    out['p_upper'],out['expected_post']=exact(groups,past,hit)
    return out

def report_subset(d,p,hit,keep,name):
    x=p.loc[keep].reset_index(drop=True)
    return test(blocks(d,x),x.t.to_numpy()<0,hit[keep],name)

def reassociate(groups,past,red):
    # Independently re-pair the second endpoints only within a time arm and block.
    results=[]
    for arm in (past,~past):
        pmf=np.array([1.])
        for g in groups:
            loc=g[arm[g]]
            a,b=red[loc].sum(axis=0)
            if a*b:
                pmf=np.convolve(pmf,hypergeom.pmf(np.arange(min(a,b)+1),len(loc),a,b))
        results.append(pmf)
    pm,fu=results
    diff=np.convolve(pm,fu[::-1])
    obs=int(red[past].all(axis=1).sum())-int(red[~past].all(axis=1).sum())
    return dict(observed_difference=obs,expected_post=float(pm@np.arange(len(pm))),
                expected_pre=float(fu@np.arange(len(fu))),p_upper=float(diff[max(0,len(fu)-1+obs):].sum()))

def sky_control(d,colour,paired,p):
    """Reuse the two sky positions with unrelated reference stars at other distances."""
    pool=np.flatnonzero(~paired&np.isfinite(colour))
    dirs=unit(d.ra,d.dec)[0]
    dist=d.dist.to_numpy()
    idx=p[['i','j']].to_numpy().ravel()
    tree=cKDTree(dirs[pool])
    sep,nbr=tree.query(dirs[idx],k=24,distance_upper_bound=np.deg2rad(1.5))
    nbr=np.append(pool,-1)[nbr]
    available=np.ones(len(d),dtype=bool)
    rows=[]
    for k in range(len(p)):
        a,b=2*k,2*k+1
        left=nbr[a]
        right=nbr[b]
        eligible=(left>=0)&available[left]&(abs(dist[left]-dist[idx[a]])>25)
        eligible2=(right>=0)&available[right]&(abs(dist[right]-dist[idx[b]])>25)
        if not eligible.any() or not eligible2.any():continue
        valid=eligible[:,None]&eligible2[None,:]&(abs(dist[left,None]-dist[right][None,:])>20)
        if not valid.any():continue
        score=sep[a,:,None]+sep[b,None,:]
        ca,cb=np.unravel_index(np.argmin(np.where(valid,score,np.inf)),score.shape)
        i,j=left[ca],right[cb]
        rows.append((k,i,j,sep[a,ca],sep[b,cb]))
        available[[i,j]]=False
    table=pd.DataFrame(rows,columns=['k','a','b','angle_a','angle_b'])
    ids=table[['a','b']].to_numpy()
    assert len(np.unique(ids))==ids.size
    # Hold the same field population as the primary baseline, leaving each star out.
    features=control_features(d)
    f_tree=cKDTree(features[pool])
    red=np.zeros(len(d),bool)
    for x in np.array_split(ids.ravel(),max(1,int(ids.size/1024))):
        nn=pool[f_tree.query(features[x],k=257)[1][:,1:]]
        assert not np.any(nn==x[:,None])
        red[x]=colour[x]>np.quantile(colour[nn],.95,axis=1)
    x=p.iloc[table.k].reset_index(drop=True)
    r=test(blocks(d,x),x.t.to_numpy()<0,red[ids].all(axis=1),'sky replacements')
    print('Median sky offset in degrees',np.rad2deg(np.median(table[['angle_a','angle_b']])))
    return r

def run():
    d,w,p0=load()
    pair0=p0[['i','j']].to_numpy()
    paired=np.zeros(len(d),bool)
    paired[pair0]=True
    assert paired.sum()==pair0.size
    colour=w.colour.to_numpy(dtype=float)
    q=thresholds(d,paired,colour)
    good=np.isfinite(colour[pair0]).all(axis=1)
    p=p0.loc[good].reset_index(drop=True)
    ids=p[['i','j']].to_numpy()
    past=p.t.to_numpy()<0
    red=colour[ids]>q[2,ids]
    blue=colour[ids]<q[0,ids]
    joint=red.all(axis=1)
    groups=blocks(d,p)
    res=[test(groups,past,joint,'red-red (primary)'),
         test(groups,past,red.any(axis=1),'at least one red'),
         test(groups,past,blue.all(axis=1),'blue-blue')]
    res.append(test(blocks(d,p0),p0.t.to_numpy()<0,good,'both pass WISE quality'))
    stats={'optical_stars':len(d),'all_clean_wise':int(np.isfinite(colour).sum()),
           'paired_candidates':len(p0),'field_controls':int((~paired&np.isfinite(colour)).sum()),
           'blocks':len(groups),'n_past_red_stars':int(red[past].sum()),
           'n_future_red_stars':int(red[~past].sum()),'repaired':reassociate(groups,past,red)}
    print('Primary',res[0],stats,flush=True)
    assignment=np.empty(len(p),dtype=int)
    for num,g in enumerate(groups): assignment[g]=num
    excess=colour[ids]-q[1,ids]
    margin=colour[ids]-q[2,ids]
    published=pd.DataFrame(dict(gaia4_a=d.source_id.to_numpy()[ids[:,0]],
              gaia4_b=d.source_id.to_numpy()[ids[:,1]],time_kyr=p.t,impact_pc=p.b,speed_kms=p.v,
              reliability=p.reliability,block=assignment,red_a=red[:,0].astype(int),red_b=red[:,1].astype(int),
              blue_a=blue[:,0].astype(int),blue_b=blue[:,1].astype(int),margin_a=margin[:,0],margin_b=margin[:,1]))
    published.to_csv(HERE/'pairs.csv',index=False,float_format='%.8g',lineterminator='\n')
    doubles=p[['t','b','v','angle','reliability','time_sd','impact_sd']].copy()
    doubles.columns=['time_kyr','impact_pc','v_kms','angle_deg','reliability','time_sd_kyr','impact_sd_pc']
    doubles['min_excess']=excess.min(axis=1)
    for k,suf in enumerate(['a','b']):
        ix=ids[:,k]
        for col in ['source_id','ra','dec','bp_rp','dist','cmd','lsr','ruwe','ecl_lat']:
            doubles[col+'_'+suf]=d[col].to_numpy()[ix]
        for col in ['designation','w2mpro','w3mpro','w2mpro_error','w3mpro_error','angular_distance']:
            doubles[col+'_'+suf]=w[col].to_numpy()[ix]
        doubles['excess_'+suf]=excess[:,k]
        doubles['floor95_'+suf]=q[2,ix]-q[1,ix]
    doubles.loc[joint].sort_values('min_excess',ascending=False).to_csv(HERE/'doubles.csv',index=False,
                                      float_format='%.10g',lineterminator='\n')
    warm=np.min(d.lsr.to_numpy()[ids],axis=1)>20
    res.append(report_subset(d,p,joint,warm,'both LSR speeds >20 km/s'))
    high=np.min(np.abs(d.b.to_numpy()[ids]),axis=1)>25
    res.append(report_subset(d,p,joint,high,'both |b| >25 deg'))
    extra=d.copy()
    # Double the original independent RV error including the 0.5 km/s floor.
    extra['radial_velocity_error']=np.sqrt(4*extra.radial_velocity_error**2+.75)
    stable=samples(extra,p[['i','j','t','v','b','angle']]).reliability.to_numpy()>=.9
    res.append(report_subset(d,p,joint,stable,'twofold RV errors'))
    extra['plx']=extra.parallax
    x,y=reference_vectors(extra)
    i,j=ids.T
    t,b,v=impact(*lightcone(x[i],x[j],y[i],y[j]))
    ok=cut(t,b,v)&((t<0)==past)
    res.append(report_subset(d,p,joint,ok,'also valid without parallax correction'))
    res.append(sky_control(d,colour,paired,p))
    print(pd.DataFrame(res).to_string(index=False),flush=True)
    (HERE/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')
    pd.DataFrame(res).to_csv(HERE/'checks.csv',index=False,float_format='%.8g',lineterminator='\n')
    np.savez(SCR/'outcomes.npz',past=past,red=red,margin=margin,block=assignment)

if __name__=='__main__':
    run()
