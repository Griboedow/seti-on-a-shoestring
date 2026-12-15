"""Blind photometric pairing followed by a fixed velocity-alignment test."""
import os
for variable in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[variable]='1'
from archive import ROOT,SCR,files,sys,time,hashlib,json
import numpy as np,pandas as pd
from collections import Counter
import pyarrow.parquet as pq

C=299792.458
SEED=4237812
TRIALS=4999
BANDS=['frequency','frequency_error','g_num_obs','global_ranking']
PATTERN=[f'derived_{k}_ecl_{v}' for k in ['primary','secondary'] for v in ['phase','depth','duration']]
VEL=['num_selected_rv','median_rv','mad_rv']

def read(item,cols):
    url,path,md5=item
    assert hashlib.md5(path.read_bytes()).hexdigest()==md5,path
    return pq.ParquetFile(path).read(columns=['source_id']+cols,use_threads=False).to_pandas()

def prepare():
    counts=Counter()
    cuts=[]
    def record(label,num):
        counts[label]+=num
    phot=list(files('light'))
    rv=list(files('motion'))
    assert len(phot)==len(rv)
    for step,(ia,ib) in enumerate(zip(phot,rv)):
        assert ia[0].split('/data/')[1].split('/Vari')[0]==ib[0].split('/data/')[1].split('/Vari')[0]
        a=read(ia,BANDS+PATTERN)
        b=read(ib,VEL)
        record('photometric_table',len(a))
        record('velocity_table',len(b))
        d=a.merge(b,on='source_id',validate='one_to_one')
        record('same_id',len(d))
        d=d[d.frequency.between(1/30.,5.)&(d.g_num_obs>=30)&(d.frequency_error>0)&(d.global_ranking>=.45)]
        record('photometry',len(d))
        d=d[(d.num_selected_rv>=8)&(abs(d.median_rv)<=300)&d.mad_rv.between(0.,15.)].copy()
        record('motion',len(d))
        d['s']=np.sqrt((C*d.frequency_error.astype(float)/d.frequency)**2+
                  (1.2533*d.mad_rv.astype(float))**2/d.num_selected_rv+1.)
        d=d[d.s<=8.]
        record('precision',len(d))
        h=d[PATTERN].to_numpy(dtype=float)
        d=d[np.isfinite(h).all(axis=1)&(h[:,[1,2,4,5]]>0).all(axis=1)].copy()
        record('paired_eclipse',len(d))
        cuts.append(d)
        if step%200==0:print('tables',step,len(phot),counts['paired_eclipse'],flush=True)
    full=pd.concat(cuts,ignore_index=True)
    assert full.source_id.is_unique and full.source_id.dtype.kind=='i'
    full['face']=full.source_id.to_numpy()>>59
    assert full.face.between(0,11).all()
    full['v']=full.median_rv.astype(float)
    full['y']=C*np.log(full.frequency)
    full['w1']=np.log(full[PATTERN[2]].astype(float))
    full['w2']=np.log(full[PATTERN[5]].astype(float))
    full['ratio']=np.log(full[PATTERN[4]].astype(float)/full[PATTERN[1]].astype(float))
    full['sep']=abs((full[PATTERN[3]].astype(float)-full[PATTERN[0]].astype(float)+.5)%1.-.5)
    full=full.sort_values(['y','source_id']).reset_index(drop=True)
    full.to_parquet(SCR/'sample.parquet',index=False)
    counts['faces']=int(full.face.nunique())
    (ROOT/'counts.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(counts,flush=True)
    return full

def eligible(d):
    # Build edges without using measured velocity values.
    y=d.y.to_numpy()
    idx=np.argsort(y,kind='stable')
    lo=np.searchsorted(y[idx],y+20,side='left')
    hi=np.searchsorted(y[idx],y+640,side='right')
    f=d.face.to_numpy()
    patterns=d[['w1','w2','ratio','sep']].to_numpy()
    limits=np.array([np.log(1.3)]*3+[.025])
    rows=[]
    for start in range(0,len(d),1000):
        part=slice(start,start+1000)
        n=hi[part]-lo[part]
        i=np.repeat(np.arange(len(y))[part],n)
        j=idx[np.arange(n.sum())+np.repeat(lo[part]-np.cumsum(n)+n,n)]
        keep=f[i]!=f[j]
        i=i[keep];j=j[keep]
        for x,tol in zip(patterns.T,limits):
            use=np.abs(x[i]-x[j])<=tol
            i=i[use];j=j[use]
        rows.append(np.column_stack([i,j]))
    pairs=np.concatenate(rows,axis=0)
    i,j=pairs.T
    dv=y[j]-y[i]
    s=d.s.to_numpy()
    tol=np.hypot(s[i],s[j])
    assert np.all((dv>=20-1.e-8)&(dv<=640+1.e-8))
    return i,j,dv,tol

def blocks(d):
    batches=[]
    for key,part in d.groupby(['face',d.mad_rv>=5],sort=True):
        ids=part.sort_values(['y','source_id']).index.to_numpy()
        bunches=[ids[k:k+24] for k in range(0,len(ids),24)]
        if len(bunches)>1 and len(bunches[-1])<12:
            tail=bunches.pop()
            bunches[-1]=np.r_[bunches[-1],tail]
        batches+=bunches
    idx=np.concatenate(batches)
    assert np.array_equal(np.sort(idx),np.arange(len(d)))
    return {n:np.stack([b for b in batches if len(b)==n]) for n in sorted(set(map(len,batches)))}

def scramble(v,groups,rng):
    other=np.empty_like(v)
    for a in groups.values():
        other[a]=rng.permuted(v[a],axis=1)
    return other

def match(edges,v):
    i,j,dy,s=edges
    hit=np.abs(dy+v[j]-v[i])<=s
    return i[hit],j[hit]

def faces(i,j,f):
    keys=np.unique(np.r_[i*12+f[j],j*12+f[i]])
    return np.unique(keys//12,return_counts=True)

def result(edges,v,f):
    i,j=match(edges,v)
    ids,degree=faces(i,j,f)
    return len(i),degree.max(initial=0)

def save(rows,name):
    pd.DataFrame(rows).to_csv(ROOT/name,index=False,float_format='%.12g')

def design(d):
    edges=eligible(d)
    f=d.face.to_numpy()
    groups=blocks(d)
    v=d.v.to_numpy()
    print('preselected pairs',len(edges[0]),flush=True)
    a=result(edges,v,f)
    b=result(edges,-v,f)
    rng=np.random.default_rng(SEED)
    null=np.array([result(edges,scramble(v,groups,rng),f) for _ in range(TRIALS)])
    out=[]
    for k,tag in enumerate(['pairs','other_faces']):
        rank=(1+np.sum(null[:,k]>=a[k]))/(1+TRIALS)
        out.append(dict(test=tag,eligible=len(edges[0]),observed=a[k],reversed=b[k],
            shuffled_mean=null[:,k].mean(),q025=np.quantile(null[:,k],.025),q975=np.quantile(null[:,k],.975),
            rank=rank,adjusted=min(1.,2*rank),passes=(rank<=.025) and (k==0 or a[k]>=3)))
    save(out,'test.csv')
    save(pd.DataFrame(null,columns=['pairs','other_faces']),'controls.csv')
    i,j=match(edges,v)
    idx,degree=faces(i,j,f)
    mult=np.zeros(len(d),dtype=int)
    mult[idx]=degree
    candidates=pd.DataFrame(dict(left=d.source_id.to_numpy()[i],right=d.source_id.to_numpy()[j],
                f1=f[i],f2=f[j],visits1=d.num_selected_rv.to_numpy()[i],visits2=d.num_selected_rv.to_numpy()[j],
                v1=v[i],v2=v[j],frequency1=d.frequency.to_numpy()[i],frequency2=d.frequency.to_numpy()[j],
                sep1=d.sep.to_numpy()[i],sep2=d.sep.to_numpy()[j],faces1=mult[i],faces2=mult[j],
                dy=d.y.to_numpy()[j]-d.y.to_numpy()[i],tolerance=np.hypot(d.s.to_numpy()[i],d.s.to_numpy()[j])))
    candidates['delta']=candidates.dy+v[j]-v[i]
    candidates['network']=np.maximum(mult[i],mult[j])
    candidates['fraction']=np.abs(candidates.delta/candidates.tolerance)
    save(candidates.sort_values(['network','fraction','left','right'],ascending=[False,True,True,True]),'matches.csv')
    print(pd.DataFrame(out).to_string(index=False),flush=True)

if __name__=='__main__':
    if '--watch' in sys.argv:
        while not all((ROOT/f'{s}.json').exists() for s in ['light','motion']):time.sleep(30)
    d=pd.read_parquet(SCR/'sample.parquet') if '--reuse' in sys.argv else prepare()
    design(d)
