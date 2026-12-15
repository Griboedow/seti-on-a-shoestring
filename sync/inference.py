"""Registered timing tests, including inference of shared parallax errors."""
import json
import numpy as np
import pandas as pd
from metadata import ROOT,CACHE

DRAWS=99999
SEED=19870829


def data(role):
    q=pd.read_csv(ROOT/'forecast.csv')
    x=q[q.role==role].copy()
    a=pd.read_csv(ROOT/f'peaks_{role}.csv')
    df=x.merge(a,on=['TICID','sector'],validate='one_to_one')
    assert len(df)==len(x)
    return df


def weight(x):
    return np.nan_to_num(np.exp(-.5*np.square(x)),nan=0.)


def summarize(value,null):
    draws=len(null)
    p=float((1+np.sum(null>=value-1e-10))/(1+draws))
    return dict(observed=float(value),null_mean=float(null.mean()),null_sd=float(null.std()),
                null_95=np.quantile(null,[.025,.975]).tolist(),upper_tail=p,n_draws=draws)


def permute(pt,time,sd,groups,coeff=None,rng_seed=SEED,pair_strength=None,draws=DRAWS):
    # pt is the strongest peak found over a whole sector, regardless of prediction.
    # No information about the A prediction enters the choice of a B peak.
    pt,time,sd=map(np.asarray,[pt,time,sd])
    coef=np.ones(len(time)) if coeff is None else np.asarray(coeff)
    rng=np.random.default_rng(rng_seed)
    observed=0.
    obs_max=0.
    null=np.zeros(draws)
    maxima=np.zeros(draws)
    for ids in groups:
        ids=np.asarray(ids,dtype=int)
        n=len(ids)
        if n==0 or not np.any(coef[ids]>0):continue
        likelihood=weight((pt[ids][None,:]-time[ids][:,None])/sd[ids][:,None])
        matrix=likelihood*coef[ids,None]
        observed+=np.trace(matrix)
        if pair_strength is not None:
            discovery,follow,discovery_weight=pair_strength
            pair=likelihood*discovery_weight[ids,None]*np.minimum(discovery[ids,None],follow[None,ids])
            obs_max=max(obs_max,float(np.diag(pair).max()))
        j=np.arange(n)
        if n==1:
            null+=matrix[0,0]
            if pair_strength is not None:maxima=np.maximum(maxima,pair[0,0])
            continue
        for start in range(0,draws,8192):
            end=min(start+8192,draws)
            shuf=rng.permuted(np.broadcast_to(j,(end-start,n)),axis=1)
            null[start:end]+=matrix[j,shuf].sum(axis=1)
            if pair_strength is not None:
                maxima[start:end]=np.maximum(maxima[start:end],pair[j,shuf].max(axis=1))
    result=summarize(observed,null)
    if pair_strength is not None:result['max_pair']=summarize(obs_max,maxima)
    return result,null


def random_phases(tab,pt,time,sd,coeff=None,seed=SEED+7):
    n=len(tab)
    k=np.ones(n) if coeff is None else np.asarray(coeff)
    lo,hi=tab.start.to_numpy(),tab.end.to_numpy()
    obs=np.sum(weight((pt-time)/sd)*k)
    rng=np.random.default_rng(seed)
    vals=np.empty(DRAWS)
    for j in range(0,DRAWS,1024):
        count=min(1024,DRAWS-j)
        x=rng.uniform(lo,hi,size=(count,n))
        vals[j:j+count]=(weight((pt[None,:]-x)/sd[None,:])*k).sum(axis=1)
    return summarize(obs,vals)


def stage_a():
    all_data=data('discovery')
    a=all_data[all_data.usable].reset_index(drop=True)
    stats=dict(usable=len(a),observed_clocks=a.grb_burst.nunique())
    for name in ['primary','negative','very_bright','by_camera','zp_minus20','zp_plus20','phases']:
        f=a[a.grb_very_bright].reset_index(drop=True) if name=='very_bright' else a
        pt=f['neg_time' if name=='negative' else 'pos_time'].to_numpy()
        target=f.tc.to_numpy().copy()
        if name in ('zp_minus20','zp_plus20'):
            dp=.02 if name=='zp_plus20' else -.02
            target-=f.delay_d.to_numpy()*dp/f.px.to_numpy()
        sd=f.sigma_d.to_numpy()
        groups=['sector','Camera'] if name=='by_camera' else ['sector']
        if name=='phases':result=random_phases(f,pt,target,sd)
        else:
            result,null=permute(pt,target,sd,f.groupby(groups).indices.values())
            if name=='primary':np.save(CACHE/'primary_null.npy',null)
        result['n']=len(f)
        result['n_in_two_sigma']=int(np.sum(abs(pt-target)<=2*sd))
        stats[name]=result
        print(name,result,flush=True)
    z=(a.pos_time-a.tc)/a.sigma_d
    a['u']=z
    a['match']=weight(z)
    a['candidate_rank']=a.match*a.pos_score
    a=a.sort_values('candidate_rank',ascending=False)
    cols=['source_id','TICID','grb_burst','sector','tc','sigma_d','pos_time','pos_score','u','match',
          'candidate_rank','pos_cadence','pos_other_8','pos_pdc_height','pdc_med','pos_bg_z','pos_cx_z','pos_cy_z']
    a[cols].to_csv(ROOT/'discovery_rank.csv',index=False,float_format='%.14g')
    stats.update(high_score_all=int((a.pos_score>=8).sum()),
                 high_score_two_sigma=int(((a.pos_score>=8)&(a.u.abs()<=2)).sum()))
    (ROOT/'discovery_test.json').write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n')
    return all_data


def condition(a):
    f=pd.read_csv(ROOT/'forecast.csv')
    h=f[f.role=='holdout'].copy()
    base=['source_id','sector','grb_burst','usable','tc','sd_plx_d','sigma_d','pos_time','pos_score','neg_time','neg_score']
    h=h.merge(a[base].rename(columns={k:'A_'+k for k in base if k!='source_id'}),
              on='source_id',validate='many_to_one')
    assert (h.grb_burst!=h.A_grb_burst).all() and (h.sector!=h.A_sector).all()
    for sign in ['pos','neg']:
        dt=h['A_'+sign+'_time']-h.A_tc
        z=dt/h.A_sigma_d
        h[sign+'_a_z']=z
        h[sign+'_nominated']=h.A_usable&(z.abs()<=2)
        h[sign+'_delta_mas']=-h.epx*h.A_sd_plx_d*z/h.A_sigma_d
        h[sign+'_prediction']=h.tc+h.sd_plx_d*h.A_sd_plx_d*z/h.A_sigma_d
    h['pred_sigma_d']=np.sqrt(h.sigma_d**2-(h.sd_plx_d*h.A_sd_plx_d/h.A_sigma_d)**2)
    assert (h.pred_sigma_d>0).all()
    subset=h[h.pos_nominated]
    print('Reserved',len(h),'nominated',len(subset),'stars',subset.source_id.nunique())
    print('Conditional error (hours)',(24*subset.pred_sigma_d).quantile([.05,.5,.95]))
    h.to_csv(ROOT/'conditional.csv',index=False,float_format='%.14g')


def specificity(h):
    # Reassign a SINGLE inferred correction to every visit of a given system.
    # A common offset in absolute mas is invariant to this reassignment.
    h=h[h.pos_nominated].reset_index(drop=True)
    keys,idx=np.unique(h.source_id,return_inverse=True)
    n=len(keys)
    if n<2:return dict(usable_stars=n)
    est=h.groupby('source_id').pos_delta_mas.first().reindex(keys).to_numpy()
    grid=np.arange(-4000,4001)*.00005
    dt=h.pos_time.to_numpy()-h.tc.to_numpy()
    scale=(h.delay_d/h.px).to_numpy()
    sd=h.pred_sigma_d.to_numpy()
    coeff=1./np.bincount(idx)[idx]
    def matrix(corrections):
        return weight((dt[:,None]+scale[:,None]*corrections[None,:])/sd[:,None])*coeff[:,None]
    shared=matrix(grid).sum(axis=0)
    vals=np.zeros((n,n))
    np.add.at(vals,idx,matrix(est))
    rng=np.random.default_rng(SEED+22)
    null=np.empty(DRAWS)
    for i in range(0,DRAWS,2048):
        j=min(i+2048,DRAWS)
        perm=rng.permuted(np.broadcast_to(np.arange(n),(j-i,n)),axis=1)
        null[i:j]=vals[np.arange(n),perm].sum(axis=1)
    obs=np.trace(vals)
    ans=summarize(obs,null)
    ans.update(usable_stars=n,best_common_shift_mas=float(grid[np.argmax(shared)]),
               common_max=float(shared.max()),nominal_zero_score=float(shared[4000]),
               beats_common=bool(obs>shared.max()))
    return ans


def stage_b():
    cond=pd.read_csv(ROOT/'conditional.csv')
    q=pd.read_csv(ROOT/'peaks_holdout.csv')
    h=cond.merge(q,on=['TICID','sector'],validate='one_to_one')
    assert len(h)==len(cond)
    h=h[h.usable].reset_index(drop=True)
    result={'usable':len(h)}
    for sign in ('pos','neg'):
        use=h[sign+'_nominated'].to_numpy()
        nstars=h.loc[use,'source_id'].nunique()
        if not nstars:continue
        count=h[sign+'_nominated'].groupby(h.source_id).transform('sum').to_numpy()
        coeff=np.where(use,1./np.maximum(1,count),0.)
        obs=h[sign+'_time'].to_numpy()
        tc=h[sign+'_prediction'].to_numpy()
        sd=h.pred_sigma_d.to_numpy()
        pa=h['A_'+sign+'_score'].fillna(0.).to_numpy()
        pb=h[sign+'_score'].fillna(0.).to_numpy()
        wa=weight(h[sign+'_a_z'].to_numpy())*use
        res,null=permute(obs,tc,sd,h.groupby('sector').indices.values(),coeff,SEED+1,
                         pair_strength=(pa,pb,wa))
        res['n_stars']=nstars
        res['visits']=int(use.sum())
        res['within_2sigma']=int((use&(np.abs(obs-tc)<=2*sd)).sum())
        result[sign]=res
        if sign=='pos':
            np.save(CACHE/'holdout_null.npy',null)
            result['by_camera']=permute(obs,tc,sd,h.groupby(['sector','Camera']).indices.values(),coeff,SEED+2)[0]
            result['identity']=specificity(h)
            h['z_transfer']=(obs-tc)/sd
            h['pair_score']=np.minimum(pa,pb)*wa*weight(h.z_transfer.to_numpy())
            h['high_pair']=use&(pa>=8)&(pb>=8)&(np.abs(h.z_transfer)<=2)
            result['high_pairs']=int(h.high_pair.sum())
            keep=['source_id','TICID','A_sector','sector','A_grb_burst','grb_burst','A_pos_time','A_pos_score',
                  'pos_a_z','pos_delta_mas','tc','sigma_d','pos_prediction','pred_sigma_d',
                  'pos_time','pos_score','z_transfer','pair_score','high_pair','pos_cadence']
            h.loc[use,keep].sort_values('pair_score',ascending=False).to_csv(
                ROOT/'pair_rank.csv',index=False,float_format='%.14g')
    print(json.dumps(result,indent=2))
    (ROOT/'holdout_test.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    import sys
    if sys.argv[1]=='discovery':condition(stage_a())
    elif sys.argv[1]=='holdout':stage_b()
    else:raise ValueError(sys.argv[1])
