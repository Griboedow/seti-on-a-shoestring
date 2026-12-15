"""Cross-system signs and rotated position angles, keeping time clusters intact."""
from download import *
from scipy.stats import binomtest
import numpy as np
import warnings,sys

def process(row):
    paths=[cache(row.dr42,p) for p in P]
    phot,ast=[ROOT/'bulk'/'scratch'/path.name for path in paths] if '--bulk' in sys.argv else paths
    if not phot.exists() or not ast.exists():return None
    d=fits.getdata(phot,1)
    a=fits.getdata(ast,1)
    for data in (d,a):
        assert set(data['source_id'])=={row.dr42}
        assert len(np.unique(data['transit_id']))==len(data)
    angles={}
    for q in a:
        x=np.asarray(q['scan_pos_angle'],dtype=float)
        if np.isfinite(x).any():
            angles[int(q['transit_id'])]=np.rad2deg(np.angle(np.nanmean(np.exp(1j*np.deg2rad(x)))))%360.
    b=pd.DataFrame({k:d[k].astype(float) for k in ('g_obs_time','g_flux','g_flux_error','g_n_obs')})
    b['transit_id']=d['transit_id'].astype(np.int64)
    b['pair']=row.pair
    b=b[np.isfinite(b.g_obs_time+b.g_flux+b.g_flux_error)&(b.g_flux>0)&(b.g_flux_error>0)&(b.g_n_obs>=8)].sort_values('g_obs_time').copy()
    med=b.g_flux.median()
    b['group']=(b.g_obs_time.diff()>1.).cumsum()
    b['angle']=b.transit_id.map(angles)
    b['deficit_ppm']=1.e6*(1-b.g_flux/med)
    b['unc_ppm']=b.g_flux_error*1.e6/med
    b['threshold']=3.5*np.maximum(1.4826*abs(b.deficit_ppm).median(),b.unc_ppm)
    b['along']=row.east*np.sin(np.deg2rad(b.angle))+row.north*np.cos(np.deg2rad(b.angle))
    return b

def group_median(x,group,mask):
    # For each random rotation, collapse within each temporal group first.
    # A group straddling a boundary contributes at most once to either side.
    arr=np.where(mask,x[None,:],np.nan)
    start,counts=np.unique(group,return_index=True,return_counts=True)[1:]
    width=counts.max()
    table=np.full((mask.shape[0],len(start),width),np.nan)
    within=np.arange(len(group))-np.repeat(start,counts)
    table[:,np.repeat(np.arange(len(counts)),counts),within]=arr
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='All-NaN slice encountered')
        grouped=np.nanmedian(table,axis=2)
        return np.nanmedian(grouped,axis=1),np.isfinite(grouped).sum(axis=1)

def analyze(b,east,north,seed,n=1999):
    u=b.dropna(subset=['angle'])
    if len(u)==0:return {},None
    g=u.group.to_numpy()
    a=np.deg2rad(u.angle.to_numpy())
    rot=np.r_[0,np.random.default_rng(seed).uniform(0,np.pi,n)]
    y=rot[:,None]+a[None,:]
    along=abs(east*np.sin(y)+north*np.cos(y))
    assert np.allclose(along[0],abs(u.along),atol=1.e-6)
    d=abs(u.deficit_ppm.to_numpy())
    e=u.unc_ppm.to_numpy()
    summary=dict(phot=len(b),n=len(u),missing=len(b)-len(u))
    info={}
    for name,mask in [('near',along<=.5),('far',along>=1.)]:
        v,c=group_median(d,g,mask)
        err,c2=group_median(e,g,mask)
        assert np.array_equal(c,c2)
        info[name]=(v,err,c)
        z=u[mask[0]]
        summary.update({name+'_'+k:v for k,v in dict(n=len(z),groups=c[0],deviation=v[0],unc=err[0],
            faint=(z.deficit_ppm>z.threshold).sum(),bright=(z.deficit_ppm< -z.threshold).sum(),
            faint15=(z.deficit_ppm>15000).sum(),bright15=(z.deficit_ppm< -15000).sum()).items()})
    eligible=(info['near'][2]>=2)&(info['far'][2]>=4)
    summary['eligible']=bool(eligible[0])
    res=[eligible]
    for j,key in enumerate(['deviation','unc']):
        v,w=info['near'][j],info['far'][j]
        summary[key+'_ratio']=v[0]/w[0] if w[0]>0 else np.nan
        res.append((v>w)&eligible)
        for group,mask in [('near',along[0]<=.5),('far',along[0]>=1)]:
            obj=u[mask].copy()
            obj['value']=abs(obj.deficit_ppm) if j==0 else obj.unc_ppm
            baseline=obj.groupby('group').value.median()
            assert np.isclose(info[group][j][0],baseline.median(),equal_nan=True)
    return summary,np.asarray(res,dtype=int)

def main():
    cat=pd.read_csv(ROOT/'systems.csv')
    records=[]
    curves=[]
    indicators=[]
    for row in cat.itertuples():
        b=process(row)
        if b is None:
            print('unavailable',row.pair,flush=True)
            continue
        curves.append(b)
        s,sim=analyze(b,row.east,row.north,62542000+row.pair)
        if sim is None:continue
        records.append(dict(pair=row.pair,**s))
        indicators.append(sim)
    assert len(records)>0
    results=pd.DataFrame(records)
    out=pd.concat(curves,ignore_index=True)
    out.to_csv(ROOT/'visits.csv',index=False,float_format='%.14g')
    results.to_csv(ROOT/'comparisons.csv',index=False,float_format='%.11g')
    obs=results[results.eligible]
    print('photometry, directions, systems, eligible',len(out),out.angle.notna().sum(),len(results),len(obs))
    print(results.filter(regex='(_n|15|bright|faint)$').sum().to_dict())
    stat=[]
    N,D,E=np.sum(indicators,axis=0)
    for k,H in [('deviation',D),('unc',E)]:
        hit=H[0]
        all_eligible=N[0]
        assert len(obs)==all_eligible and (obs[k+'_ratio']>1).sum()==hit
        p=binomtest(int(hit),int(all_eligible),.5,alternative='greater').pvalue if all_eligible else np.nan
        # The null denominator varies when the orientation changes. Compare
        # standardized excess signs, treating an empty rotation as zero.
        z=(2*H-N)/np.sqrt(np.maximum(1,N))
        stat.append(dict(test=k,wins=hit,eligible=all_eligible,binomial=p,
                   median_ratio=obs[k+'_ratio'].median(),rotation_rank=(z>=z[0]).mean()))
    scores=pd.DataFrame(stat)
    print(scores.to_string(index=False))
    scores.to_csv(ROOT/'tests.csv',index=False,float_format='%.12g')
    pd.DataFrame(dict(draw=np.arange(len(N)),eligible=N,deviation_wins=D,error_wins=E)).to_csv(ROOT/'rotations.csv',index=False)
    A=pd.read_csv(ROOT.parent/'gaiapair'/'geometry.csv').query("star=='B'").copy()
    A['along']=A.along_arcsec
    A['threshold']=A.threshold_ppm
    hd,sim=analyze(A,(234.27627912099547-234.27554810217075)*3600*np.cos(np.deg2rad(-19.143)),
                  (-19.143578321506954+19.142973564135147)*3600,62542000)
    print('HD 139139',hd['deviation_ratio'],hd['unc_ratio'])
    pd.DataFrame([hd]).to_csv(ROOT/'hd139139.csv',index=False,float_format='%.10g')

if __name__=='__main__':main()
