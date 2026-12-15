"""One artificial host per trial, with the other real stars competing for nomination."""
import dataclasses
from score import np,pd,ROOT,save,verify,all_data,masks,summary,randomized,time,sys
LEVELS=(.025,.05,.10,.20)

def add(s,amp):
    # A shift by a fraction of the original visit median in raw flux, followed
    # by recomputing that median, is exact in visit-normalized coordinates.
    f=s.flux.copy()+1.
    e=s.noise.copy()
    mid=masks(s,s.phase)[0]
    f[mid]+=np.array([-amp,amp])
    for v in np.unique(s.visit):
        use=s.visit==v
        base=np.median(f[use],axis=0)
        if (base<=0).any():raise ValueError('nonpositive injected visit')
        f[use]/=base
        e[use]/=base
    return dataclasses.replace(s,flux=f-1.,noise=e)

def run():
    verify()
    ids=pd.read_csv(ROOT/'controls.csv').source_id.tolist()
    setids=set(ids)
    ranks=pd.read_csv(ROOT/'ranking.csv')
    ranks=ranks[ranks.eligible].sort_values(['score','source_id'],ascending=[False,True])
    a={s.sid:s for s in all_data('early') if s.sid in setids}
    b={s.sid:s for s in all_data('late') if s.sid in setids}
    rows=[]
    for j,sid in enumerate(ids):
        other=ranks[ranks.source_id!=sid].head(12)
        for amp in LEVELS:
            early=summary(add(a[sid],amp)) if sid in a else {}
            late=summary(add(b[sid],amp)) if sid in b else {}
            score=early.get('score',-np.inf)
            stronger=(other.score>score)|((other.score==score)&(other.source_id<sid))
            selected=early.get('eligible',False) and stronger.sum()<12
            reliable=early.get('eligible',False) and late.get('eligible',False)
            both=early.get('gate',False) and late.get('gate',False)
            count=k=0
            p=np.nan
            if selected and both:count,k,p=randomized(add(b[sid],amp),late['score'])
            rows.append(dict(source_id=sid,amplitude=amp,coverage=reliable,nominated=selected,
                       both=both,valid=count,ties_or_stronger=k,p=p,passed=count>=1024 and p*12<=.05))
        if j%25==0:print(j,'of',len(ids),flush=True)
    d=pd.DataFrame(rows)
    save(d,'injections.csv')
    q=d.groupby('amplitude').agg(trials=('source_id','size'),**{
            k:(k,'sum') for k in ['coverage','nominated','both','passed']}).reset_index()
    save(q,'power.csv')
    print(q.to_string(index=False))
    verify()
if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'validation.csv').exists():time.sleep(60)
    run()
