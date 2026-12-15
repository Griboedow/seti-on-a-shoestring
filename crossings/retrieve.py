"""Fetch the two archived SPOC files at the preselected locations."""
from pathlib import Path
from types import SimpleNamespace
import hashlib,json,sys,time,shutil
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'sync'))
import archive
archive.CACHE=SCR

EARLY=['schedule.py','intersect.py','choose.py','retrieve.py','score.py','protocol.md','methods.md','checks.md','test_paths.py',
       'targets.csv','counts.json','controls.csv','intervals.csv','lists.csv',
       '../footprints/trajectory.npz','../footprints/predict.py','../footprints/orbit.py',
       '../footprints/timecheck.py','../footprints/predictions.csv','../sync/archive.py']
LATE=EARLY+['plan_lock.json','files.csv','ranking.csv','predictions.csv']

def sha(name):
    p=ROOT/name
    b=p.read_bytes()
    if p.suffix not in ('.npz','.gz'):b=b.replace(b'\r\n',b'\n')
    return hashlib.sha256(b).hexdigest()

def verify(late=False,create=False):
    names=LATE if late else EARLY
    path=ROOT/('lock.json' if late else 'plan_lock.json')
    if create:
        with path.open('x',newline='\n') as f:json.dump({k:sha(k) for k in names},f,indent=2);f.write('\n')
    hashes=json.loads(path.read_text())
    assert sorted(names)==sorted(hashes)
    for k,v in hashes.items():assert sha(k)==v,k

def tasks():
    stars=pd.read_csv(ROOT/'targets.csv')
    assert len(stars)==1024 and stars.tic.is_unique
    for r in stars.itertuples():
        for k in '12':
            yield SimpleNamespace(TICID=r.tic,**{j:getattr(r,j+k) for j in ('sector','Camera','CCD')})

def run():
    verify()
    for folder in ('sync/cache','footprints/scratch'):
        for p in (ROOT.parent/folder).glob('pattern_*.txt'):
            if not (SCR/p.name).exists():shutil.copyfile(p,SCR/p.name)
    results={}
    for i in range(3):
        for r in tasks():
            key=(r.TICID,r.sector)
            if key in results and results[key]['status'] in ['ok','not_listed']:continue
            if not archive.lcpath(*key).exists():time.sleep(2.+5*i)
            z=archive.download(r)
            if z['status']=='ok':
                assert z['camera']==r.Camera and z['ccd']==r.CCD
            results[key]=z
            if len(results)%20==0 or z['status']!='ok':
                print(time.strftime('%H:%M:%S',time.gmtime()),len(results),r.TICID,r.sector,z['status'],flush=True)
                pd.DataFrame(results.values()).to_csv(SCR/'status.csv',index=False)
    records=pd.DataFrame(results.values())
    print(records.status.value_counts().to_dict())
    assert len(records)==2048 and records.status.isin(['ok','not_listed']).all()
    verify()
    records.to_csv(SCR/'files.tmp',index=False,lineterminator='\n',float_format='%.15g')
    (SCR/'files.tmp').replace(ROOT/'files.csv')

if __name__=='__main__':
    if '--lock' in sys.argv:verify(create=True)
    else:run()
