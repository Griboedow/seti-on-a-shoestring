"""Read the locked sample from MAST's public AWS mirror."""
from pathlib import Path
import hashlib,json,sys,time,shutil
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
sys.path.insert(0,str(ROOT.parent/'sync'))
import archive
archive.CACHE=SCR

INPUTS=['events.py','orbit.py','timecheck.py','schedule.py','predict.py','retrieve.py','detect.py','test_beam.py',
        'protocol.md','methods.md','timecheck.csv','trajectory.npz','vectors.csv',
        'lists.csv','visits.csv.gz','counts.json','crossings.csv','predictions.csv']

def sha(name):
    p=ROOT/name
    b=p.read_bytes()
    if p.suffix not in ('.npz','.gz'):b=b.replace(b'\r\n',b'\n')
    return hashlib.sha256(b).hexdigest()

def verify():
    hashes=json.loads((ROOT/'lock.json').read_text())
    assert sorted(INPUTS)==sorted(hashes)
    for k,v in hashes.items():assert sha(k)==v,k

def run():
    verify()
    d=pd.read_csv(ROOT/'predictions.csv').rename(columns={'tic':'TICID'})
    assert len(d)==107 and d.TICID.is_unique
    for p in (ROOT.parent/'sync/cache').glob('pattern_*.txt'):
        if not (SCR/p.name).exists():shutil.copyfile(p,SCR/p.name)
    results={}
    for i in range(3):
        for r in d.itertuples():
            if r.TICID in results and results[r.TICID]['status'] in ['ok','not_listed']:continue
            if not archive.lcpath(r.TICID,r.sector).exists():time.sleep(2.+5*i)
            z=archive.download(r)
            results[r.TICID]=z
            if len(results)%10==0 or z['status']!='ok':
                print(len(results),r.TICID,z['status'],flush=True)
    records=pd.DataFrame(results.values())
    print(records.status.value_counts().to_dict())
    assert records.status.isin(['ok','not_listed']).all()
    records.to_csv(ROOT/'files.csv',index=False,lineterminator='\n',float_format='%.15g')
    verify()

if __name__=='__main__':
    if '--lock' in sys.argv:
        with (ROOT/'lock.json').open('x') as f:json.dump({k:sha(k) for k in INPUTS},f,indent=2);f.write('\n')
        verify()
    else:run()
