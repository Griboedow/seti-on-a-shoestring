"""One signed projection per star on a phase chosen without the reserved visits."""
from model import ROOT,verify,save,read,summarize,data,difference,score,np,pd,hashlib,json
from shifts import null
import sys
LOCK=['protocol.md','methods.md','prepare.py','model.py','shifts.py','check.py','coverage.csv',
      'training.csv','predictions.csv','controls.csv']

def check(create=False):
    verify()
    p=ROOT/'lock.json'
    digests={k:hashlib.sha256((ROOT/k).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for k in LOCK}
    if create:
        with p.open('x',newline='\n') as f:
            json.dump(digests,f,indent=2)
            f.write('\n')
    assert json.loads(p.read_bytes())==digests

def validate(sid,a,pair,zero):
    out=dict(usable=False,match=False,passed=False)
    row=difference(pair)
    if row is None:
        return out
    b=score(row,zero)
    delta=(b['phase']-a['phase']+.5)%1.-.5
    match=a['gate'] and b['gate'] and a['sign']==b['sign'] and abs(delta)<=.1
    t=2*np.pi*a['phase']
    proj=a['sign']*(b['x']*np.cos(t)+b['y']*np.sin(t))
    dist=null(pair[0][:3],pair[1][:3],a['phase'],a['sign'],[int(sid),190433])
    rank=(1+np.sum(dist>=proj-1.e-12))/(len(dist)+1.)
    return dict(**b,usable=True,delta=delta,match=bool(match),projection=proj,valid=len(dist),
                rank=rank,passed=bool(match and len(dist)>=2048 and rank*12<=.05))

def inject(pair,state,phase,level):
    return tuple((p,y+(j==state)*level*(1+np.cos(2*np.pi*(p-phase))),v,e)
                 for j,(p,y,v,e) in enumerate(pair))

def power(held,top,zero):
    train=read(False)
    ids=pd.read_csv(ROOT/'controls.csv').source_id
    by_id=lambda d:{sid:data(q) for sid,q in d[d.source_id.isin(ids)].groupby('source_id')}
    early,late=by_id(train),by_id(held)
    cutoff=top.score.min()
    base=top.zero.iloc[0]
    rows=[]
    for i,sid in enumerate(ids):
        rng=np.random.default_rng([int(sid),1287])
        phase,state=rng.random(),int(rng.integers(2))
        for level in [0.,.03,.05,.10,.20]:
            r=score(difference(inject(early[sid],state,phase,level)),base)
            result=validate(sid,r,inject(late[sid],state,phase,level),zero)
            enters=r['score']>=cutoff-1.e-10
            rows.append(dict(source_id=sid,level=level,state=state,phase=phase,train=r['score'],
                   enters=enters,gate=r['gate'],valid=result['usable'],match=result['match'],
                   rank=result.get('rank',np.nan),passed=result['passed'],selected=result['passed'] and enters))
        if i%50==0:
            print(i,flush=True)
    stats=pd.DataFrame(rows)
    save(stats,'injections.csv')
    q=stats.groupby('level').agg(n=('source_id','size'),enters=('enters','sum'),gate=('gate','sum'),
           usable=('valid','sum'),match=('match','sum'),passed=('passed','sum'),selected=('selected','sum'))
    print(q)
    save(q.reset_index(),'power.csv')

def run():
    check()
    top=pd.read_csv(ROOT/'predictions.csv')
    held=read(True)
    q=summarize(held)
    zero=q.zero.iloc[0]
    print(len(q),'reserved fits. Population shift',zero,flush=True)
    rows=[]
    for r in top.to_dict('records'):
        sid=int(r['source_id'])
        g=data(held[held.source_id==sid])
        rows.append(dict(source_id=sid,**validate(sid,r,g,zero)))
    v=pd.DataFrame(rows)
    save(v,'validation.csv')
    print(v.reindex(columns=['source_id','change','amplitude','delta','match','rank','passed']).round(5).to_string(index=False),flush=True)
    if '--power' in sys.argv:
        power(held,top,zero)
    check()

if __name__=='__main__':
    if '--lock' in sys.argv:
        check(True)
    else:
        run()
