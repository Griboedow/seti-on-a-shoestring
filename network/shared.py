"""Blind scan over all common carrier frequencies, counting each star only once.
All widths in Hz. Shuffling radial velocities keeps all lines of a star together.
"""
import numpy as np,pandas as pd,sys,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
C=299792.458
WIDTHS=[3000.,10000.,30000.]
def peak(f,id,w):
    # f is sorted inside each star. Merge overlapping windows from one star,
    # then count the number of active stars at every possible left endpoint.
    cut=np.r_[True,(np.diff(f)>w)|(np.diff(id)!=0),True]
    begins=np.sort(f[cut[:-1]]-w)
    ends=np.sort(f[cut[1:]])
    counts=np.arange(1,len(begins)+1)-np.searchsorted(ends,begins,side='left')
    j=np.argmax(counts)
    return int(counts[j]),begins[j]
def verify():
    rng=np.random.default_rng(12876)
    for _ in range(100):
        id=np.repeat(np.arange(20),rng.integers(1,20,size=20))
        f=rng.integers(20,170,len(id));f=f[np.lexsort([f,id])]
        for w in [1,5,12]:
            score,x=peak(f,id,w)
            slow=max(len(np.unique(id[(f>=v)&(f<=v+w)])) for v in np.unique(f))
            assert score==slow==len(np.unique(id[(f>=x)&(f<=x+w)]))
def trial(df,stars,kind,n,seed):
    # Stratify by sky longitude to retain some of the sky-dependent
    # Galactic velocity field. No frequency information enters the strata.
    rng=np.random.default_rng(seed)
    df=df.sort_values(['name','helio_hz']).reset_index(drop=True)
    s=stars.sort_values('ra_deg').reset_index(drop=True)
    ids=pd.Index(s.name).get_indexer(df.name)
    assert np.min(ids)>=0
    v=s.RV.to_numpy()
    a=df.helio_hz.to_numpy()
    blocks=np.array_split(np.arange(len(s)),max(1,len(s)//25))
    result=[]; best=[]
    for k in range(n+1):
        vv=v if k==0 else v[np.concatenate([rng.permutation(b) for b in blocks])]
        f=a*(1+vv[ids]/C)
        peaks=[peak(f,ids,w) for w in WIDTHS]
        result.append([p[0] for p in peaks])
        if k==0:
            best=peaks
            for w,(val,x) in zip(WIDTHS,peaks):
                subset=df[(f>=x-1e-5)&(f<=x+w+1e-5)]
                assert subset.name.nunique()==val
                subset.to_csv(ROOT/f'{kind}_{int(w)}_peak.csv',index=False)
    res=np.array(result)
    pd.DataFrame(res,columns=[str(int(w)) for w in WIDTHS]).to_csv(ROOT/f'{kind}_trials.csv',index=False)
    rows=[]
    for j,w in enumerate(WIDTHS):
        obs,x=best[j]; scores=res[1:,j]
        rows.append(dict(group=kind,width=int(w),n_stars=df.name.nunique(),rows=len(df),peak_stars=obs,left_hz=x,null_median=np.median(scores),null_p95=np.quantile(scores,.95),trials=n,ge=int(sum(scores>=obs)),p=(1+sum(scores>=obs))/(n+1)))
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    return rows
def injections(d,stars,trialfile,seed,n=200):
    """Add catalog entries downstream of all selection steps, over random bands.
    This checks the stacker only and says nothing about antenna sensitivity."""
    null=pd.read_csv(trialfile).iloc[1:]
    threshold=int(np.quantile(null['10000'],1-.05/6,method='higher'))+1
    s=stars.sort_values('ra_deg').reset_index(drop=True)
    d=d.sort_values(['name','helio_hz'])
    ids=pd.Index(s.name).get_indexer(d.name)
    f=d.rest_hz.to_numpy()
    rng=np.random.default_rng(seed)
    results=[]
    for k in sorted(set([3,5,10,20,threshold,threshold+3,threshold*2])):
        if k>len(s): continue
        count=0
        for _ in range(n):
            line=rng.uniform(1.36e9,1.88e9)
            ix=rng.choice(len(s),k,replace=False)
            ff=np.r_[f,line*(1+rng.normal(0,s.e_RV.values[ix])/C)]
            labs=np.r_[ids,ix]
            order=np.lexsort([ff,labs])
            val,l=peak(ff[order],labs[order],10000.)
            count+=int(val>=threshold and l-1<=line<=l+10001)
        results.append(dict(injected=k,past_threshold_and_localized=count,trials=n,required_stars=threshold))
    return results
if __name__=='__main__':
    verify()
    preview='--preview' in sys.argv
    prefix='preview_' if preview else ''
    d=pd.read_csv(ROOT/(prefix+'selected.csv'))
    m=pd.read_csv(ROOT/(prefix+'scans.csv'))
    s=m[m.reliable & (m.off_count>=2)].drop_duplicates('name')
    rows=[];power=[]
    for i,flag in enumerate(['matched','quiet']):
        sub=d[d[flag]].copy()
        tag=prefix+flag
        rows.extend(trial(sub,s,tag,199 if preview else 4999,61006+i))
        if not preview:
            for z in injections(sub,s,ROOT/f'{tag}_trials.csv',71250+i):
                power.append(dict(group=flag,**z))
    res=pd.DataFrame(rows)
    res['bonferroni_p']=(res.p*len(res)).clip(upper=1)
    res.to_csv(ROOT/f'{prefix}results.csv',index=False)
    if not preview: pd.DataFrame(power).to_csv(ROOT/'power.csv',index=False)

