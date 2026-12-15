"""Rank early orbital clocks, save predicted dates and check eight untouched schedules."""
from pairs import *
import json,hashlib,time
from datetime import datetime,timezone

def sha(path):
    return hashlib.sha256((ROOT/path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()

def inputs():
    return {f:sha(f) for f in ['protocol.md','schedules.csv','pairs.py','clocks.py','survey_pairs.py',
              '../relay/model.py','../relay/planets.csv','../relay/fetch.py','../relay/mask.csv']}

def utc():return datetime.now(timezone.utc)

def save(a,path):
    a.to_csv(ROOT/path,index=False,float_format='%.15g',lineterminator='\n')

def byhost(kic,paths,split,output):
    obs=kepler.load(kic,split)
    channels=['PDCSAP_FLUX'] if split=='early' else ['PDCSAP_FLUX','SAP_FLUX']
    result=[]
    records=[]
    for name in channels:
        frames=[(q,measure(q,name)[0]) for q in obs]
        for r in paths.itertuples():
            row,series,scores=evaluate(r,frames)
            result.append(dict(**row,channel=name))
            key=dict(kic=kic,src=r.src,dst=r.dst,channel=name)
            records.extend([dict(**key,**e) for e in series])
            np.save(output/f'{r.src}_{r.dst}_{name}.npy',scores)
    fn=output/f'{kic}.json'
    fn.with_suffix('.tmp').write_text(json.dumps((result,records),default=lambda z:z.item()))
    fn.with_suffix('.tmp').replace(fn)

def selection(ranks,meta):
    best=(ranks[ranks.eligible].sort_values(['rank','pair_score','kic','src','dst'],
            ascending=[True,False,True,True,True]).drop_duplicates('kic').head(8).copy())
    assert len(best)==8 and best.kic.is_unique
    save(best,'predictions.csv')
    sched=pd.read_csv(ROOT/'schedules.csv')
    where=sched.merge(best[['kic','src','dst']],validate='one_to_one')
    times=[]
    for r in where.itertuples():
        a,b=dates(r)
        times.extend([dict(kic=r.kic,src=r.src,dst=r.dst,departure_bkjd=x,arrival_bkjd=y)
               for x,y in zip(a,b)])
    save(pd.DataFrame(times),'forecast.csv')
    lock=dict(inputs=meta,predictions=sha('predictions.csv'),forecast=sha('forecast.csv'))
    (ROOT/'lock.json').write_text(json.dumps(lock,indent=2))
    print('Eligible',ranks.eligible.sum(),'of',len(ranks))
    print(best[['origin','destination','trips','quarters','strong_q','rank']].to_string(index=False))

def confirm(ranks):
    c=ranks.copy()
    c['adjusted']=np.minimum(1.,8*c['rank'])
    c['passes']=c.eligible&(c.adjusted<=.05)&(c.launch_score>0.)&(c.arrival_score>0.)&(c.strong_q>=3)
    save(c,'checked.csv')
    print(c[['origin','destination','channel','trips','strong_q','rank','adjusted','passes']].to_string(index=False))

def run(split,watch=False):
    meta=inputs()
    todo=pd.read_csv(ROOT/'schedules.csv')
    if split=='late':
        lock=json.loads((ROOT/'lock.json').read_text())
        assert lock==dict(inputs=meta,predictions=sha('predictions.csv'),forecast=sha('forecast.csv'))
        todo=todo.merge(pd.read_csv(ROOT/'predictions.csv')[['kic','src','dst']],validate='one_to_one')
        assert len(todo)==8
    out=SCR/hashlib.sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()[:10]/split
    out.mkdir(exist_ok=True,parents=True)
    pending=list(todo.kic.unique())
    while pending:
        for kic in list(pending):
            if not (kepler.SCR/str(kic)/(split+'.json')).exists():continue
            if not (out/f'{kic}.json').exists():
                byhost(int(kic),todo[todo.kic==kic],split,out)
                print(utc().isoformat(timespec='seconds'),split,kic,len(pending)-1,flush=True)
            pending.remove(kic)
        if pending:
            if not watch or utc()>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):return
            time.sleep(120)
    assert meta==inputs()
    rows=[];ev=[]
    for kic in todo.kic.unique():
        a,b=json.loads((out/f'{kic}.json').read_text())
        rows.extend(a);ev.extend(b)
    scores=pd.DataFrame(rows)
    save(scores,split+'.csv')
    selected=pd.DataFrame(ev)
    if split=='early':
        selection(scores,meta)
        selected=selected.merge(pd.read_csv(ROOT/'predictions.csv')[['kic','src','dst']])
    else:confirm(scores)
    save(selected,split+'_pairs.csv')

if __name__=='__main__':run('late' if '--late' in sys.argv else 'early','--watch' in sys.argv)
