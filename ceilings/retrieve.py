"""Download post-catalogue curves in rank order, reusing verified local copies."""
from levels import ROOT,SCR,sys,pd,np,save,hashlib,json
import time,shutil
sys.path.insert(0,str(ROOT.parent/'sync'))
import archive
archive.CACHE=SCR

INPUT=['protocol.md','methods.md','levels.py','retrieve.py','search.py','test_levels.py',
     'plan.csv','peaks.csv','levels.csv','counts.json','../footprints/events.py',
     '../footprints/visits.csv.gz','../footprints/predictions.csv','../sync/archive.py']

def digest(name):
    f=ROOT/name
    body=f.read_bytes()
    if not name.endswith('.gz'):body=body.replace(b'\r\n',b'\n')
    return hashlib.sha256(body).hexdigest()

def verify(create=False):
    path=ROOT/'lock.json'
    if create:
        with path.open('x',newline='\n') as f:json.dump({k:digest(k) for k in INPUT},f,indent=2);f.write('\n')
    h=json.loads(path.read_bytes())
    assert sorted(INPUT)==sorted(h)
    for k,v in h.items():assert digest(k)==v,k

def run():
    verify()
    d=pd.read_csv(ROOT/'plan.csv').rename(columns={'tic':'TICID'})
    for folder in ('crossings/scratch','sync/cache','footprints/scratch'):
        for p in (ROOT.parent/folder).glob('pattern_*.txt'):
            if not (SCR/p.name).exists():shutil.copyfile(p,SCR/p.name)
    results={}
    for trial in range(3):
        for r in d.itertuples():
            key=(r.TICID,r.sector)
            if key in results and results[key]['status'] in ['ok','not_listed']:continue
            local=archive.lcpath(*key)
            if not local.exists():
                for folder in ('crossings/scratch','sync/cache'):
                    path=ROOT.parent/folder/local.name
                    if path.exists():
                        shutil.copyfile(path,local)
                        break
            if not local.exists():time.sleep(2.+5*trial)
            z=archive.download(r)
            if z['status']=='ok':
                assert z['TICID']==r.TICID and z['sector']==r.sector
                assert z['camera']==r.Camera and z['ccd']==r.CCD
            results[key]=z
            if len(results)%25==0 or z['status']!='ok':
                print(time.strftime('%H:%M:%S',time.gmtime()),len(results),r.TICID,z['status'],flush=True)
                save(pd.DataFrame(results.values()),'scratch/status.csv')
    files=pd.DataFrame(results.values())
    assert len(files)==len(d) and files.status.isin(['ok','not_listed']).all()
    print(files.status.value_counts().to_dict())
    verify()
    save(files,'scratch/finished.csv')
    (SCR/'finished.csv').replace(ROOT/'files.csv')

if __name__=='__main__':
    if '--lock' in sys.argv:verify(True)
    else:run()
