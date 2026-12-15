"""Only after a metadata match, retrieve TESS photometry and predict ZTF excess."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pointings import ROOT,SCR,save,np,pd,hashlib,time
from space import measure
import json
import sys
LOCK=['protocol.md','selection.md','colours.md','colours.py','colours.csv','pointings.py','targets.py',
      'schedules.csv','tiles.csv','polygons.csv','geometry.csv','space.py','space.md','predict.py','tess.csv','predictions.csv',
      'palomar.py','../arrivals/ground.py','../arrivals/geometry.py']

def verify(create=False):
    p=ROOT/'lock.json'
    digests={k:hashlib.sha256((ROOT/k).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for k in LOCK}
    if create:
        with p.open('x',newline='\n') as f:
            json.dump(digests,f,indent=2)
            f.write('\n')
    assert json.loads(p.read_bytes())==digests

def run():
    x=pd.read_csv(ROOT/'geometry.csv').head(256)
    print('frames',len(x),flush=True)
    records={}
    for trial in range(3):
        work=[r for r in x.itertuples() if r.node not in records]
        if not work: break
        if trial: time.sleep(20*trial)
        with ThreadPoolExecutor(max_workers=3) as pool:
            jobs={pool.submit(measure,r):r for r in work}
            for job in as_completed(jobs):
                r=jobs[job]
                v=job.result()
                if v['status'].startswith('error_') and trial<2:
                    print(r.node,v['status'],flush=True)
                    continue
                records[r.node]=dict(node=r.node,**v)
                if len(records)%20==0: print(len(records),flush=True)
    d=pd.DataFrame([records[i] for i in x.node])
    print(d.status.value_counts().to_string())
    save(d,'tess.csv')
    y=x.merge(d[['node','status','lower','crowd']],on='node',validate='one_to_one')
    y=y[(y.status=='ok')&(y.lower>0.)].copy()
    y['expected']=.60*y.lower
    factor=np.where(y.filtercode=='zg',1.80,.85)
    y['hot_model']=np.where(y.Teff.between(2500,4000),factor*y.lower,np.nan)
    p=y.sort_values(['expected','node'],ascending=[False,True]).head(64)
    print('positive',len(y),'reserved',len(p))
    print(p[['TIC','node','filtercode','expected','hot_model','dt']].head().to_string(index=False))
    save(p,'predictions.csv')
    verify(True)

if __name__=='__main__': run()
