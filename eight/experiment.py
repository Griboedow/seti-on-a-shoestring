"""Select early peaks in four reference frames and separately validate them."""
from stack import *
from datetime import datetime,timezone
import time
ALL=FRAMES+('receiver',)
def select(y):
    options=y.copy();locations=[]
    for i in range(3):
        j=options.argmax()
        locations.append(j)
        options[abs(GRID-GRID[j])<1000]=-np.inf
    return np.array(locations)
def percentile(y,x):return float((y>=x-1.e-7).mean())
def session_scores(x):
    # Three ON and three OFF in each session. Limit the influence of a
    # very strong interference scan, then cap each combined session too.
    v=np.clip(x,-6,6)
    on=np.apply_along_axis(robust,-1,v[:,::2].sum(axis=1))
    off=np.apply_along_axis(robust,-1,v[:,1::2].sum(axis=1))
    diff=np.apply_along_axis(robust,-1,on-off)
    return np.clip(np.stack([on,off,diff],axis=1),-5,5)
def aggregate(v):return np.apply_along_axis(robust,-1,v.sum(axis=0))
def evaluate(split,spectra):
    # spectra has session, scan, frame, frequency as axes
    assert spectra.shape==(4,6,5,len(GRID))
    sessions=session_scores(spectra)
    total=aggregate(sessions)
    out=[];visits=[];native=[]
    if split=='late':prior=pd.read_csv(ROOT/'early.csv')
    for i,body in enumerate(FRAMES):
        a,b,d=total[:,i,:]
        idx=select(d) if split=='early' else prior[prior.frame==body].idx.to_numpy()
        assert len(idx)==3
        for rk,j in enumerate(idx):
            pn=percentile(a,a[j]);pf=percentile(b,b[j]);pc=percentile(d,d[j])
            npositive=int((sessions[:,2,i,j]>0).sum())
            p=min(1.,12*max(pn,pc))
            base=dict(frame=body,rank=rk+1,idx=j,reference_hz=GRID[j])
            out.append(dict(**base,contrast=d[j],target=a[j],other=b[j],rank_on=pn,rank_off=pf,
                 rank_contrast=pc,positive_sessions=npositive,adjusted_12=p if split=='late' else np.nan,
                 passes=bool(p<=.05 and npositive>=3 and pf>.01) if split=='late' else None))
            for u,raw in enumerate(spectra):
                group=u+(4 if split=='late' else 0)
                visits.append(dict(**base,session=group,target=sessions[u,0,i,j],other=sessions[u,1,i,j],
                    contrast=sessions[u,2,i,j],receiver_contrast=sessions[u,2,4,j]))
                for k,sp in enumerate(raw):
                    native.append(dict(**base,session=group,part=k,score=sp[i,j],
                        receiver=sp[4,j],sky='target' if k%2==0 else 'other'))
    a=pd.DataFrame(out)
    a.to_csv(ROOT/(split+'.csv'),index=False,float_format='%.12g')
    pd.DataFrame(visits).to_csv(ROOT/(split+'_sessions.csv'),index=False,float_format='%.12g')
    pd.DataFrame(native).to_csv(ROOT/(split+'_scans.csv'),index=False,float_format='%.12g')
    np.savez_compressed(SCR/(split+'_totals.npz'),total=total,visits=sessions)
    return a
def experiment(split,watch=False):
    lock=ROOT/'early.json'
    if split=='late':
        p=json.loads(lock.read_text())
        assert p['inputs']==inputs() and p['selection']==file_hash(ROOT/'early.csv')
    q=table()
    q=q.iloc[:24] if split=='early' else q.iloc[24:]
    fingerprint=hashlib.sha256(json.dumps(inputs(),sort_keys=True).encode()).hexdigest()[:12]
    with np.load(SCR/'paths.npz') as v:models={k:v[k] for k in ALL}
    loc=SCR/'processed'/fingerprint
    loc.mkdir(parents=True,exist_ok=True)
    records=[]
    for i,r in q.iterrows():
        p=SCR/(r.key+'.npz')
        while not p.exists():
            if not watch or datetime.now(timezone.utc)>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):
                print('Waiting for',r.key,flush=True)
                return
            time.sleep(60)
        dest=loc/(r.key+'.npy')
        if not dest.exists():
            x=scan(r,{k:models[k][i] for k in ALL})
            with dest.with_suffix('.tmp').open('wb') as f:np.save(f,x)
            dest.with_suffix('.tmp').replace(dest)
            print(datetime.now(timezone.utc).isoformat(timespec='seconds'),r.key,'scored',flush=True)
        records.append(np.load(dest))
    scores=np.stack(records).reshape(4,6,5,len(GRID))
    assert np.isfinite(scores).all()
    results=evaluate(split,scores)
    meta=dict(inputs=inputs(),selection=file_hash(ROOT/'early.csv'),split=split,n_freq=len(GRID),
              keys=q.key.tolist(),cache=fingerprint)
    (ROOT/(split+'.json')).write_text(json.dumps(meta,indent=2))
    print(results.round(5).to_string(index=False))
if __name__=='__main__':experiment('late' if '--late' in sys.argv else 'early','--watch' in sys.argv)
