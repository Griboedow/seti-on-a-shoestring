"""What level of repeated optical pulses would this two-date test detect?"""
from survey_pairs import *

CHALLENGES=[('blank',0.,1.,0.),('both',1.,1.,0.),('both',2.,1.,0.),('both',4.,1.,0.),
       ('both',8.,1.,0.),('both',4.,.5,0.),('both',4.,.2,0.),('both',4.,1.,30.),
       ('both',4.,1.,120.),('departure',4.,1.,0.),('arrival',4.,1.,0.)]

def subset():
    d=pd.read_csv(ROOT/'schedules.csv')
    d['order']=[hashlib.sha256(f'20261215/{a}/{b}'.encode()).hexdigest() for a,b in zip(d.src,d.dst)]
    return d.sort_values('order').drop_duplicates('kic').head(128).reset_index(drop=True)

def simulate(r):
    obs=kepler.load(r.kic,'early')
    pre={q.number:indices(q,r) for q in obs}
    base=[measure(q)[1] for q in obs]
    # One shared realization of phase errors and occurrence per selected schedule.
    a,b=dates(r,START-r.travel,END+r.travel)
    rng=np.random.default_rng([314159,int(r.kic)])
    prob=rng.random(len(a))
    errors=rng.normal(size=(2,len(a)))
    noise_ppm=np.nanmedian([1.e6*s/np.nanmedian(q.fields['PDCSAP_FLUX']) for q,s in zip(obs,base)
                                 if np.isfinite(s)]) if np.isfinite(base).any() else np.nan
    rows=[]
    for mode,amp,duty,jitter in CHALLENGES:
        frames=[]
        for q,s in zip(obs,base):
            extra=np.zeros_like(q.t)
            for j,u in enumerate([a,b]):
                if (j==0 and mode=='arrival') or (j==1 and mode=='departure'):continue
                t=u+errors[j]*jitter/1440.
                good=(t>=q.t[0])&(t<=q.t[-1])&(prob<duty)
                if np.isfinite(s):np.add.at(extra,nearest(q.t,t[good]),amp*s)
            frames.append((q,measure(q,extra=extra)[0]))
        v,_,_=evaluate(r,frames,pre)
        ok=bool(v['eligible'] and 8*v['rank']<=.05 and v['launch_score']>0.
                 and v['arrival_score']>0. and v['strong_q']>=3)
        rows.append(dict(mode=mode,amplitude=amp,duty=duty,jitter_min=jitter,
                  scatter_ppm=noise_ppm,test_pass=ok,**v))
    return rows

def sensitivity(watch):
    cases=subset()
    meta=dict(inputs=inputs(),code=sha('recovery.py'))
    folder=SCR/'recover'/hashlib.sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()[:10]
    folder.mkdir(exist_ok=True,parents=True)
    ready=[]
    while len(ready)<len(cases):
        for r in cases.itertuples():
            if r.kic in ready:continue
            if not (kepler.SCR/str(r.kic)/'early.json').exists():continue
            dst=folder/f'{r.kic}.json'
            if not dst.exists():
                result=simulate(r)
                dst.with_suffix('.tmp').write_text(json.dumps(result,default=lambda z:z.item()))
                dst.with_suffix('.tmp').replace(dst)
                print(utc().isoformat(timespec='seconds'),r.kic,len(ready)+1,flush=True)
            ready.append(r.kic)
        if len(ready)==len(cases):break
        if not watch or utc()>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):return
        time.sleep(150)
    assert meta==dict(inputs=inputs(),code=sha('recovery.py'))
    d=pd.DataFrame([x for k in cases.kic for x in json.loads((folder/f'{k}.json').read_text())])
    s=d.groupby(['mode','amplitude','duty','jitter_min'],sort=False,as_index=False).agg(
          n=('kic','size'),covered=('eligible','sum'),passing=('test_pass','sum'))
    save(d,'injections.csv')
    save(s,'recovery.csv')
    print(s.to_string(index=False),flush=True)

if __name__=='__main__':sensitivity('--watch' in sys.argv)
