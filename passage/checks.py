"""Synthetic schedule and mask checks without opening a light curve."""
from pairs import *
import json

def checks():
    paths=pd.read_csv(ROOT/'schedules.csv')
    verify(paths)
    rng=np.random.default_rng(2026121506)
    r=next(paths[paths.synodic.between(7,8)].itertuples())
    clean=[];lit=[];one=[];total=0
    for i in range(8):
        t=125+90*i+kepler.CADENCE*np.arange(4100)
        t+=.001*np.sin(t*.02)
        f=1.e5+rng.normal(0.,2.,len(t))
        q=kepler.Quarter(r.kic,i,t,dict(PDCSAP_FLUX=f),rng.random(len(t))>.015)
        ph,a,b=indices(q,r)
        for offset in [0,1,41,302,2198,4095]:
            mod=r._replace(launch=r.launch+offset*r.synodic/N)
            u,v=dates(mod,t.min(),t.max())
            assert np.array_equal(nearest(t,u),a[ph==offset])
            assert np.array_equal(nearest(t,v),b[ph==offset])
        x=np.zeros(len(t))
        y=x.copy()
        x[a[ph==0]]=15.
        y[b[ph==0]]=15.
        clean.append((q,measure(q)[0]))
        lit.append((q,measure(q,extra=x+y)[0]))
        one.append((q,measure(q,extra=x)[0]))
        total+=int((ph==0).sum())
    original,_,_=evaluate(r,clean)
    both,ev,_=evaluate(r,lit)
    single,_,_=evaluate(r,one)
    assert 8<both['trips']<total and both['strong_q']>=3
    assert both['rank']<.01 and both['pair_score']>single['pair_score']
    assert all(abs(e['arrival_sample']-e['departure_sample']-r.travel)<1.001*kepler.CADENCE for e in ev)
    assert min(both['launch_score'],both['arrival_score'])>0
    summary=dict(physical_clocks=len(paths),brute_force_phases=6,quarters=8,
        possible=total,retained=len(ev),blank_rank=original['rank'],paired_rank=both['rank'],
        blank_score=original['pair_score'],one_end_score=single['pair_score'],paired_score=both['pair_score'])
    (ROOT/'checks.json').write_text(json.dumps(summary,indent=2,default=lambda z:z.item()))
    print(summary)
if __name__=='__main__':checks()
