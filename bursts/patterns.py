"""Search for common time-frequency packets independent of a uniform redshift.
CHIME/FRB Catalog 2, DOI 10.11570/25.0066. This is a catalog-level test.
"""
from pathlib import Path
import numpy as np,pandas as pd,requests,hashlib,json
ROOT=Path(__file__).resolve().parent
URL='https://assets.chime-frb.ca/catalogs/catalog2/releases/20251231/data/chimefrbcat2.csv'
def get():
    p=ROOT/'chimefrbcat2.csv'
    if not p.exists():
        r=requests.get(URL,timeout=60); r.raise_for_status()
        p.write_bytes(r.content)
    d=pd.read_csv(p)
    assert len(d)==5045 and d.event_id.nunique()==4539
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest())
    return d
def windows(d,k):
    records=[]
    for event,x in d.groupby('event_id'):
        if len(x)<k or x.sidelobe_flag.any() or x.excluded_flag.any():continue
        x=x.sort_values('mjd_inf')
        name=x.tns_name.iloc[0]
        source=x.repeater_name.iloc[0] if pd.notna(x.repeater_name.iloc[0]) else name
        t=(x.mjd_inf.to_numpy()-x.mjd_inf.iloc[0])*86400
        f=x.peak_freq.to_numpy()*1e6
        w=x.width_fitb.to_numpy()
        if not (np.isfinite(t).all() and np.isfinite(f).all()): continue
        for j in range(len(x)-k+1):
            sl=slice(j,j+k)
            dt=np.diff(t[sl]);fr=f[sl]
            if min(dt)<.001 or min(fr)<405e6 or max(fr)>795e6: continue
            r=dict(name=name,source=source,start=j,ra=x.ra.iloc[0],dec=x.dec.iloc[0])
            r.update({f'dt_{i}_ms':v*1000 for i,v in enumerate(dt)})
            r.update({f'freq_{i}_mhz':v/1e6 for i,v in enumerate(fr)})
            r.update({f'width_{i}_ms':v*1000 for i,v in enumerate(w[sl])})
            records.append(r)
    return pd.DataFrame(records)
def run(d,k,n=9999):
    records=windows(d,k)
    records.to_csv(ROOT/f'windows_{k}.csv',index=False)
    t=records.filter(regex='^dt_').to_numpy()/1e3
    f=records.filter(regex='^freq_').to_numpy()*1e6
    logs=np.log(t*np.sqrt(f[:,1:]*f[:,:-1]))
    ratio=np.diff(np.log(f),axis=1)
    src=records.source.to_numpy()
    idx1,idx2=np.triu_indices(len(t),1)
    ra,dec=np.deg2rad(records[['ra','dec']].to_numpy().T)
    uv=np.c_[np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)]
    mask=(src[idx1]!=src[idx2]) & (np.sum(uv[idx1]*uv[idx2],axis=1)<np.cos(np.deg2rad(5)))
    i,j=idx1[mask],idx2[mask]
    dl=logs[i]-logs[j]
    hi,lo=np.max(dl,axis=1),np.min(dl,axis=1)
    spectral=np.max(abs(ratio[i]-ratio[j]),axis=1)
    distance=np.maximum(spectral,np.maximum(hi,-lo))
    best=distance.argmin()
    pairs=pd.DataFrame(dict(first=records.name.values[i],second=records.name.values[j],a=records.start.values[i],b=records.start.values[j],worst_factor=np.exp(distance),timing_factor=np.exp(np.maximum(hi,-lo)),spectral_factor=np.exp(spectral)))
    pairs.sort_values('worst_factor').to_csv(ROOT/f'pairs_{k}.csv',index=False)
    # A null model for *absolute* clock locking: change the time scale of
    # each whole burst without scrambling the internal order, overlapping
    # windows, measured spectral shape or the measured ratio of gaps.
    durations=records.copy()
    durations['scale']=np.log(t).mean(axis=1)
    grouped=durations.groupby('name').agg(scale=('scale','median'),n=('name','size'),src=('source','first'))
    keys=pd.Index(grouped.index).get_indexer(records.name)
    s=grouped.scale.to_numpy()
    rng=np.random.default_rng(8679+k)
    trials=[]
    for mode in ['permutation','local_jitter']:
        vals=[]
        for start in range(0,n,100):
            num=min(100,n-start)
            if mode=='permutation':
                shift=s[np.argsort(rng.random((num,len(s))),axis=1)]-s
            else:
                # A continuous surrogate retaining each event's approximate scale.
                shift=rng.uniform(-np.log(1.25),np.log(1.25),size=(num,len(s)))
            change=shift[:,keys[i]]-shift[:,keys[j]]
            score=np.maximum(np.maximum(hi+change,-lo-change),spectral)
            vals.extend(np.min(score,axis=1))
        trials.append(vals)
    null=np.array(trials)
    pd.DataFrame(dict(permutation=np.exp(null[0]),local_jitter=np.exp(null[1]))).to_csv(ROOT/f'null_{k}.csv',index=False)
    report=dict(k=k,windows=len(t),events=records.name.nunique(),sources=records.source.nunique(),pairs=len(i),best=pairs.iloc[best].to_dict(),n=n)
    for l,key in enumerate(['permutation','jitter']):
        report[key+'_p']=(1+int(np.sum(null[l]<=distance[best]+1e-12)))/(1+n)
        report[key+'_median_factor']=float(np.exp(np.median(null[l])))
    print(report)
    print(records.iloc[[i[best],j[best]]].to_string(index=False))
    return report
if __name__=='__main__':
    d=get()
    results=[run(d,k) for k in [3,4]]
    (ROOT/'results.json').write_text(json.dumps(results,indent=2))

