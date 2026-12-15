"""Population test. A validation run requires a saved and unmodified discovery choice."""
from pathlib import Path
import numpy as np,pandas as pd,sys,json,hashlib
from project import LAGS,OUT,ROOT,CACHE
R=19999
def load(split,partial=False):
    df=pd.read_csv(ROOT/'selection.csv')
    df=df[df.split==split].copy()
    inputs=[];rejected=[];records=[];meta=[]
    for r in df.itertuples():
        p=OUT/(r.tns_name+'.npz')
        if not p.exists():
            if not partial: raise FileNotFoundError(p)
            continue
        meta.append(json.loads((CACHE/(r.tns_name+'.json')).read_text()))
        with np.load(p) as g:
            if 'rejected' in g.files:
                rejected.append(r.tns_name)
                continue
            assert np.array_equal(g['lag'],LAGS)
            if np.min(g['coverage'])<.8 or g['core_fraction']<.90 or g['n_effective']<100 or not np.isfinite(g['score']).all():
                rejected.append(r.tns_name)
                continue
            inputs.append({k:g[k] for k in g.files})
            records.append({**r._asdict(),'dt_s':float(g['dt']),'coverage':float(np.min(g['coverage'])),'core_fraction':float(g['core_fraction']),'effective_channels':float(g['n_effective']),'clipped_cells':int(g['clipped'])})
    cat=pd.DataFrame(records)
    print(split,'read',len(meta),'usable',len(cat),'sources',cat.source.nunique(),'rejected',len(rejected))
    return cat,{k:np.stack([z[k] for z in inputs]) for k in inputs[0]},meta,rejected
def collapse(a,src):
    names,idx,cnt=np.unique(src,return_inverse=True,return_counts=True)
    b=np.zeros((len(names),a.shape[1]))
    np.add.at(b,idx,a)
    return b/cnt[:,None]
def test(x,idx=None,seed=9214):
    rng=np.random.default_rng(seed)
    mean=x.mean(axis=0)
    j=int(np.argmax(mean)) if idx is None else int(idx)
    null=[]
    for i in range(0,R,500):
        r=rng.choice([-1.,1.],size=(min(500,R-i),len(x)))@x/len(x)
        null.extend(r.max(axis=1) if idx is None else r[:,j])
    p=(1+int(np.sum(np.array(null)>=mean[j]-1e-12)))/(1+R)
    return dict(n_src=len(x),lag=int(LAGS[j]),mean=float(mean[j]),one_sided_p=p,randomizations=R,null95=float(np.quantile(null,.95)))
def run(split,partial=False):
    assert split in ('discovery','validation')
    prior=None
    if split=='validation':
        prior=json.loads((ROOT/'discovery.json').read_text())
        assert prior['analysis_sha256']==hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    d,a,meta,rejected=load(split,partial)
    if partial:
        print('Completeness diagnostics only.')
        return
    e=a['score'][:,:,0]; y=a['score'][:,:,1]
    # Bound single-event influence before giving each source equal weight.
    delta=np.clip((y-e)/np.sqrt(2.),-4,4)
    source=collapse(delta,d.source.to_numpy())
    j=None if prior is None else int(np.where(LAGS==prior['primary']['lag'])[0][0])
    result=test(source,j)
    l=int(np.where(LAGS==result['lag'])[0][0])
    remove=np.argmax(source[:,l])
    controls=dict(without_top=test(np.delete(source,remove,axis=0),l),one_off=test(delta[d.repeater_name.isna()],l))
    for label,z in [('reversed_spectrum',a['reversed']),('split0',a['split'][:,:,:,0]),('split1',a['split'][:,:,:,1])]:
        v=np.clip((z[:,:,1]-z[:,:,0])/np.sqrt(2),-4,4)
        use=np.isfinite(v).all(axis=1)
        if use.any():controls[label]=test(collapse(v[use],d.source.to_numpy()[use]),l)
    raw=dict(analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),primary=result,controls=controls,rejected=rejected,events=len(d),sources=len(source))
    print(raw,flush=True)
    (ROOT/f'{split}.json').write_text(json.dumps(raw,indent=2))
    pd.DataFrame(dict(lag=LAGS,ms=LAGS*np.median(a['dt'])*1000,mean_difference=source.mean(axis=0),sem=source.std(axis=0,ddof=1)/np.sqrt(len(source)),mean_late=y.mean(axis=0),mean_early=e.mean(axis=0))).to_csv(ROOT/f'{split}_lags.csv',index=False)
    hits=[]
    for i,r in d.iterrows():
        for side,score in [(1,y[i]),(0,e[i])]:
            k=int(np.argmax(score))
            band=a['bands'][i,k,side]
            hits.append(dict(name=r.tns_name,source=r.source,late=side,lag=int(LAGS[k]),ms=float(LAGS[k]*a['dt'][i]*1000),score=float(score[k]),opposite=float(a['score'][i,k,1-side]),even=a['split'][i,k,side,0],odd=a['split'][i,k,side,1],reverse=a['reversed'][i,k,side],top_fraction=np.max(abs(band))/max(1e-9,np.sum(abs(band))),captured=a['coverage'][i,k],effective=r.effective_channels))
    pd.DataFrame(hits).sort_values('score',ascending=False).to_csv(ROOT/f'{split}_peaks.csv',index=False)
    pd.DataFrame(meta).drop(columns=['time_utc']).to_csv(ROOT/f'{split}_inputs.csv',index=False)
    cols=['tns_name','source','snr_fitb','width_fitb','scat_time','dm_fitb','dt_s','coverage','core_fraction','effective_channels','clipped_cells']
    summary=d[cols].reset_index(drop=True)
    for code,arr in [('early',e),('late',y),('gain',a['injection_gain'])]:
        summary=pd.concat([summary,pd.DataFrame(arr,columns=[f'{code}_{lag}' for lag in LAGS])],axis=1)
    summary.to_csv(ROOT/f'{split}_scores.csv',index=False,float_format='%.10g')
    rec=[]
    for signal in [0,.01,.03,.05,.10,.20,.30,.50]:
        f=y+signal*a['injection_gain']
        ok=(np.abs(LAGS[f.argmax(axis=1)]-35)<=2)&(f.max(axis=1)>5.)
        rec.append(dict(fraction=signal,recovered=int(np.sum(ok)),attempts=len(y)))
    pd.DataFrame(rec).to_csv(ROOT/f'{split}_recovery.csv',index=False)
if __name__=='__main__': run(sys.argv[1],'--partial' in sys.argv)

