"""Compare colour harmonics in two epochs without refitting the orbital clock."""
from prepare import ROOT,SCR,read,verify,save,hashlib,np,pd
import json

def data(q):
    return tuple(tuple(g[k].to_numpy() for k in ['phase','y','visit','error']) for _,g in q.groupby('era'))

def matrix(phase):
    t=2*np.pi*phase
    return np.column_stack((np.ones(len(t)),np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)))

def solve(seq):
    p,y,v,e=seq
    x=matrix(p)
    if np.linalg.cond(x)>8.:
        return
    w=np.linalg.pinv(x)
    b=w@y
    scatter=np.sum((y-x@b)**2)/(len(y)-5)
    cov=(w*np.maximum(e**2,scatter))@w.T
    return b,cov

def difference(pair):
    first,last=map(solve,pair)
    if first is None or last is None:
        return
    b=last[0]-first[0]
    cov=first[1]+last[1]
    amp=np.linalg.norm(b[1:3])
    unit=b[1:3]/max(amp,1.e-15)
    return dict(raw=b[0],x=b[1],y=b[2],amplitude=amp,second=np.linalg.norm(b[3:5]),
                mean_error=np.sqrt(cov[0,0]),amp_error=np.sqrt(unit@cov[1:3,1:3]@unit))

def score(row,zero):
    mean=row['raw']-zero
    sign=1 if mean>=0 else -1
    phase=(np.arctan2(sign*row['y'],sign*row['x'])/(2*np.pi))%1.
    amp=row['amplitude']
    ratio=amp/max(abs(mean),1.e-15)
    score=min(abs(mean)/max(row['mean_error'],1.e-15),amp/max(row['amp_error'],1.e-15))/(1+abs(ratio-1))
    passed=bool(min(abs(mean),amp)>=.025 and .5<=ratio<=1.5)
    return dict(**row,zero=zero,change=mean,sign=sign,ratio=ratio,phase=phase,score=score,gate=passed)

def summarize(d):
    rows=[]
    for sid,q in d.groupby('source_id'):
        delta=difference(data(q))
        if delta is not None:
            rows.append(dict(source_id=sid,**delta))
    zero=np.median([r['raw'] for r in rows])
    return pd.DataFrame([score(r,zero) for r in rows])

def training():
    verify()
    d=read(False)
    q=summarize(d)
    top=q.sort_values(['score','source_id'],ascending=[False,True]).head(12)
    listed=pd.DataFrame({'source_id':q.source_id})
    listed['hash']=[hashlib.sha256(f'oneside/{sid}'.encode()).hexdigest() for sid in listed.source_id]
    controls=listed.sort_values('hash').head(512)
    print(len(q),'well-conditioned',q.gate.sum(),'pass training')
    print(top[['source_id','change','amplitude','second','phase','score','gate']].round(5).to_string(index=False))
    save(q,'training.csv')
    save(top,'predictions.csv')
    save(controls,'controls.csv')

if __name__=='__main__': training()
