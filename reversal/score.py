"""One fixed optical phase. Preserve the cadence and band pairing in all shifts."""
from retrieve import pd,np,ROOT,SCR,digest,verify,save,sys,json,time,hashlib
from measure import clean,TARGETS
from dataclasses import dataclass
INDEX=TARGETS.set_index('source_id')
LOCK=['targets.py','retrieve.py','measure.py','score.py','protocol.md','methods.md',
      'targets.csv','counts.json','positions.csv','early_files.csv','ranking.csv','nominations.csv','controls.csv']
REPS=4095

@dataclass
class Curve:
    sid:int
    phase:np.ndarray
    visit:np.ndarray
    duration:float
    secondary:float
    width:float
    flux:np.ndarray
    noise:np.ndarray

def curve(ident,q,med):
    r=INDEX.loc[ident]
    phases=(q.bjd.to_numpy()-r.reference_time)*r.frequency-r.p_phase
    visit=np.unique(q.visit,return_inverse=True)[1]
    return Curve(ident,(phases+.5)%1.-.5,visit,r.p_duration,r.s_phase-r.p_phase,r.s_duration,
                 q[['f1','f2']].to_numpy()/med-1.,q[['e1','e2']].to_numpy()/med)

def masks(s,p):
    x=p/s.duration
    safe=~(np.abs((p-s.secondary+.5)%1.-.5)<=.5*s.width)
    return (safe&(abs(x)<=.19),safe&(x>=-1.05)&(x<=-.55),safe&(x>=.55)&(x<=1.05))

def valid(s,parts):
    return all(a.sum()>=n and np.unique(s.visit[a]).size>=3 for a,n in zip(parts,[6,8,8]))

def statistic(y,e,parts):
    mid,left,right=parts
    a,b,c=(np.median(y[mask],axis=0) for mask in parts)
    scatter=1.4826*np.median(np.vstack([abs(y[left]-b),abs(y[right]-c)]),axis=0)
    scale=np.maximum(scatter,np.median(e,axis=0))
    diffs=np.array([b-a,c-a])*[1.,-1.]
    factor=np.sqrt(1./mid.sum()+1./np.array([left.sum(),right.sum()]))
    score=np.min(diffs/(scale[None,:]*factor[:,None]))
    return float(score),diffs

def summary(s):
    parts=masks(s,s.phase)
    base=dict(source_id=s.sid,scans=len(s.phase),visits=int(s.visit.max()+1),
              centre=parts[0].sum(),left=parts[1].sum(),right=parts[2].sum(),
              time_groups=len(np.unique(s.visit[parts[0]])),eligible=valid(s,parts))
    if not base['eligible']:return dict(**base,gate=False)
    score,d=statistic(s.flux,s.noise,parts)
    return dict(**base,score=score,drop1_left=d[0,0],drop1_right=d[1,0],
                rise2_left=d[0,1],rise2_right=d[1,1],weakest=d.min(),gate=d.min()>=.025)

def randomized(s,observed):
    rng=np.random.default_rng(s.sid^263007)
    count=strong=0
    for _ in range(REPS):
        phi=(s.phase+rng.random(s.visit.max()+1)[s.visit]+.5)%1.-.5
        a=masks(s,phi)
        if not valid(s,a):continue
        count+=1
        value,_=statistic(s.flux,s.noise,a)
        strong+=int(value>=observed-1.e-12)
    return count,strong,(1.+strong)/(count+1.)

def all_data(name):
    for i,chunk in enumerate(pd.read_csv(ROOT/f'{name}_files.csv').itertuples()):
        for ident,q,med in clean(chunk):
            yield curve(ident,q,med)
        if i%20==0:print(name,i,flush=True)

def early():
    rows=[summary(s) for s in all_data('early')]
    d=pd.DataFrame(rows)
    assert d.source_id.is_unique
    save(d.sort_values('source_id'),'ranking.csv')
    nom=d[d.eligible].sort_values(['score','source_id'],ascending=[False,True]).head(12)
    save(nom,'nominations.csv')
    c=TARGETS[['source_id']].copy()
    c['order']=[hashlib.sha256(f'power:{k}'.encode()).hexdigest() for k in c.source_id]
    save(c.sort_values('order')[['source_id']].head(512),'controls.csv')
    (ROOT/'lock.json').write_text(json.dumps({f:digest(ROOT/f) for f in LOCK},indent=2)+'\n')
    print('With data, eligible, gate',len(d),int(d.eligible.sum()),int(d.gate.sum()))
    print(nom[['source_id','score','weakest','gate']].to_string(index=False))

def test():
    verify()
    nom=pd.read_csv(ROOT/'nominations.csv').set_index('source_id')
    rows=[]
    for s in all_data('late'):
        r=summary(s)
        if s.sid in nom.index and r['eligible']:
            n,k,p=randomized(s,r['score'])
            r.update(valid_shifts=n,ties_or_stronger=k,p=p,adjusted=min(1.,12*p),
                     passed=bool(nom.loc[s.sid,'gate'] and r['gate'] and n>=1024 and 12*p<=.05))
        rows.append(r)
    d=pd.DataFrame(rows).set_index('source_id')
    save(d.reset_index(),'later.csv')
    out=nom[['gate','score','weakest']].add_prefix('early_').join(d,how='left')
    save(out.reset_index(),'validation.csv')
    print(out.reindex(columns=['early_gate','gate','weakest','valid_shifts','p','passed']).to_string())
    verify()

if __name__=='__main__':
    late='--late' in sys.argv
    if '--watch' in sys.argv:
        need='late_files.csv' if late else 'early_files.csv'
        while not (ROOT/need).exists():time.sleep(60)
    if late:test()
    else:early()
