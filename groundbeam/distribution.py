"""One uniform route through IRSA PSF catalogues and unflagged DR24 time series."""
from predict import ROOT,SCR,save,np,pd,hashlib,verify,time
import geometry,frames,mirror,ground
from concurrent.futures import ThreadPoolExecutor,as_completed
from palomar import test
from pathlib import Path
import json
STORE=SCR/'ztf'
assert frames.STORE==mirror.STORE==STORE

def setup():
    verify()
    p=pd.read_csv(ROOT/'predictions.csv').set_index('node')
    keys=['expid','field','ccdid','qid','filtercode']
    ids=','.join(map(str,sorted(p.expid.unique())))
    images=geometry.irsa('confirm.tbl',frames.COLS,f'expid in ({ids}) and infobits<33554432')
    dates=images.set_index(keys)
    rows=dates.loc[list(p[keys].itertuples(index=False,name=None))]
    assert (np.abs(rows.obsjd.to_numpy()-p.obsjd.to_numpy())*86400.<.3).all()
    assert rows.exptime.eq(30.).all()
    p['filefracday']=rows.filefracday.to_numpy()
    mirror.exposures=p
    ground.check=mirror.check
    return p

def one(r):
    # A missing transfer is an error, never a photometric non-detection.
    for attempt in range(3):
        try:
            a,b=test(r)
            return dict(node=r.name,**a),[dict(node=r.name,**v) for v in b]
        except Exception as err:
            print(r.name,type(err).__name__,str(err)[:160],flush=True)
            if attempt==2 or '403' in str(err) or '429' in str(err): raise
            time.sleep(20*(attempt+1))

def run():
    p=setup()
    d={}
    print(len(p),'confirmed exposures',flush=True)
    with ThreadPoolExecutor(max_workers=2) as workers:
        jobs={workers.submit(one,r):i for i,r in p.iterrows()}
        for job in as_completed(jobs):
            i=jobs[job]
            d[i]=job.result()
            s=d[i][0]
            print(time.strftime('%H:%M:%S',time.gmtime()),len(d),i,s['status'],len(d[i][1]),flush=True)
    rows=[d[i][0] for i in p.index]
    near=[r for i in p.index for r in d[i][1]]
    result=pd.DataFrame(rows)
    result['oid']=pd.array([v.get('oid') for v in rows],dtype='Int64')
    save(result,'dr24.csv')
    save(pd.DataFrame(near),'dr24_controls.csv')
    files=[dict(file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest())
           for f in sorted(STORE.iterdir()) if f.is_file() and f.suffix in ['.fits','.json','.csv']]
    save(pd.DataFrame(files),'dr24_files.csv')
    print(result.status.value_counts().to_string())
    print({k:int(result[k].eq(True).sum()) for k in result if k.endswith(('testable','visible','missing'))})
    verify()

if __name__=='__main__': run()
