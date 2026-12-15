"""Sequentially test an inertial clock and deliberate orbital compensation."""
from forecast import *
from scipy.ndimage import correlate1d
sys.path.insert(0,str(ROOT.parent/'eight'))
from stack import robust,normalize,kernel,file_hash
from datetime import datetime,timezone

def inputs():
    return {f:file_hash(ROOT/f) for f in ['archive.csv','headers.csv','forecast.csv','parkes.py',
        'forecast.py','download.py','protocol.md','search.py','../eight/stack.py','../network/selected.csv']}

def filter_row(z,first,channel,grid,ratios):
    width=abs(ratios[2]-ratios[0])*grid[len(grid)//2]/channel
    h=kernel(width)
    ix=(grid*ratios[1]-first)/channel
    start=int(np.floor(ix.min()))-len(h)-2
    stop=int(np.ceil(ix.max()))+len(h)+2
    assert start>=0 and stop<len(z)
    sm=correlate1d(z[start:stop],h,mode='constant')
    return np.interp(ix-start,np.arange(len(sm)),sm).astype('f4')

def read(r):
    with np.load(SCR/f'{r.key}_{r.band}.npz') as raw:
        y=raw['power']
        valid=raw['valid']
    assert y.shape==(ROWS,r.stop-r.first) and np.all(valid)
    return y

def score_scan(r,h,track,power=None):
    if power is None:power=read(r)
    first=(h.fch1+h.foff*r.first)*1.e6
    step=h.foff*1.e6
    assert step>0
    grid=2.*r.anchor_hz+OFFSETS
    paths=np.concatenate([track,np.ones_like(track[:1])])
    out=np.zeros((len(paths),len(grid)),dtype='f8')
    for i,y in enumerate(power):
        z,_=normalize(y)
        for k,rates in enumerate(paths):out[k]+=filter_row(z,first,step,grid,rates[i])
    return np.stack([robust(v) for v in out]).astype('f4')

def combine(q,x):
    days=sorted(q.day.unique())
    results=[]
    for day in days:
        obs=np.clip(x[q.day.to_numpy()==day],-6.,6.)
        assert len(obs)%2==0
        target=np.apply_along_axis(robust,-1,obs[::2].sum(axis=0))
        other=np.apply_along_axis(robust,-1,obs[1::2].sum(axis=0))
        contrast=np.apply_along_axis(robust,-1,target-other)
        results.append(np.clip(np.stack([target,other,contrast]),-5.,5.))
    visits=np.stack(results)
    return np.apply_along_axis(robust,-1,visits.sum(axis=0)),visits

def pick(x):
    answer=[len(OFFSETS)//2]
    tmp=x.copy()
    for _ in range(3):
        tmp[abs(OFFSETS-OFFSETS[answer[-1]])<1000]=-np.inf
        answer.append(tmp.argmax())
    return np.array(answer)

def rank(x,value):return float((x>=value-1.e-7).mean())

def evaluate(q,x,band,split):
    total,visits=combine(q,x)
    np.savez_compressed(SCR/f'{split}_b{band}.npz',total=total,visits=visits)
    out=[];dates=[];scans=[]
    for k,frame in enumerate(FRAMES):
        a,b,d=total[:,k]
        if split=='early':indices=pick(d)
        else:
            prior=pd.read_csv(ROOT/'early.csv')
            indices=prior[(prior.band==band)&(prior.frame==frame)].idx.to_numpy()
        assert len(indices)==4 and OFFSETS[indices[0]]==0.
        for u,j in enumerate(indices):
            meta=dict(band=band,frame=frame,selection=u,idx=j,offset_hz=OFFSETS[j],
                  reference_hz=2*q.anchor_hz.iloc[0]+OFFSETS[j])
            pn=rank(a,a[j]);pf=rank(b,b[j]);pc=rank(d,d[j])
            npositive=int((visits[:,2,k,j]>0).sum())
            p=min(1.,16*max(pn,pc))
            ok=p<=.05 and npositive>=4 and pf>.01
            out.append(dict(**meta,target=a[j],reference=b[j],contrast=d[j],positive_dates=npositive,
                rank_target=pn,rank_reference=pf,rank_contrast=pc,adjusted_16=p if split=='late' else None,
                passes=ok if split=='late' else None))
            for n,day in enumerate(sorted(q.day.unique())):
                dates.append(dict(**meta,day=day,target=visits[n,0,k,j],reference=visits[n,1,k,j],
                    contrast=visits[n,2,k,j],receiver_contrast=visits[n,2,2,j]))
            for n,r in enumerate(q.itertuples()):
                scans.append(dict(**meta,key=r.key,source=r.source,day=r.day,score=x[n,k,j],
                                  receiver=x[n,2,j],other_motion=x[n,1-k,j]))
    return out,dates,scans

def main(split,watch=False):
    if split=='late':
        p=json.loads((ROOT/'early.json').read_text())
        assert inputs()==p['inputs'] and file_hash(ROOT/'early.csv')==p['selection']
    q=pairs()
    masks=pd.read_csv(ROOT/'forecast.csv')
    with np.load(SCR/'paths.npz') as data:paths=data['ratio']
    digest=hashlib.sha256(json.dumps(inputs(),sort_keys=True).encode()).hexdigest()[:10]
    cache=SCR/'processed'/digest
    cache.mkdir(parents=True,exist_ok=True)
    metadata=[]
    masks=masks[masks.split==split].copy()
    for r in masks.itertuples():
        i=int(q.index[q.key==r.key][0])
        h=q.loc[i]
        p=SCR/f'{r.key}_{r.band}.npz'
        while not p.exists():
            if not watch or datetime.now(timezone.utc)>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):
                print('Next input',p.name)
                return
            time.sleep(60)
        dest=cache/(p.stem+'.npy')
        if not dest.exists():
            x=score_scan(r,h,paths[:,r.band,i])
            with dest.with_suffix('.tmp').open('wb') as b:np.save(b,x)
            dest.with_suffix('.tmp').replace(dest)
            print(datetime.now(timezone.utc).isoformat(timespec='seconds'),dest.name,'scored',flush=True)
        metadata.append(json.loads(p.with_suffix('.json').read_text()))
    outputs=[[],[],[]]
    for b in [0,1]:
        g=masks[masks.band==b]
        assert list(g.key)==list(q[q.split==split].key)
        scores=np.stack([np.load(cache/f'{k}_{b}.npy') for k in g.key])
        assert scores.shape==(len(g),3,len(OFFSETS)) and np.isfinite(scores).all()
        for dst,group in zip(outputs,evaluate(g,scores,b,split)):dst.extend(group)
    for sub,arr in zip(['','_dates','_scans'],outputs):
        pd.DataFrame(arr).to_csv(ROOT/f'{split}{sub}.csv',index=False,float_format='%.14g')
    lock=dict(inputs=inputs(),selection=file_hash(ROOT/'early.csv'),cache=digest,split=split,
              keys=[r['key']+'_'+str(r['band']) for r in metadata],sha256=[r['sha256'] for r in metadata])
    (ROOT/f'{split}.json').write_text(json.dumps(lock,indent=2))
    print(pd.DataFrame(outputs[0]).round(5).to_string(index=False))
if __name__=='__main__':main('late' if '--late' in sys.argv else 'early','--watch' in sys.argv)
