"""Download only one chronological half of the TESS two-minute light curves."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import sys,time,shutil,hashlib,json
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'sync'))
import archive
archive.CACHE=SCR
for path in (ROOT.parent/'sync/cache').glob('pattern_*.txt'):
    if not (SCR/path.name).exists():shutil.copyfile(path,SCR/path.name)

def product(r):
    row=SimpleNamespace(TICID=int(r.tic),sector=int(r.sector),Camera=int(r.Camera),CCD=int(r.CCD))
    res=archive.download(row)
    if res['status']=='ok':
        assert res['camera']==r.Camera and res['ccd']==r.CCD
    return res

def run(split):
    if split=='late':
        from survey import verify
        verify()
    files=pd.read_csv(ROOT/'seasons.csv')
    files=files[files.split==split].sort_values(['tic','sector'])
    d=files[['tic','sector']].drop_duplicates()
    assert len(d)==len(files)
    results={}
    for attempt in range(3):
        work=[r for r in files.itertuples() if (r.tic,r.sector) not in results or
              results[r.tic,r.sector]['status'] not in ['ok','not_listed']]
        if not work:break
        with ThreadPoolExecutor(2) as pool:
            for i,res in enumerate(pool.map(product,work),1):
                key=res['TICID'],res['sector']
                results[key]=res
                if len(results)%25==0 or i==len(work):
                    partial=pd.DataFrame(list(results.values()))
                    partial.to_csv(SCR/f'{split}_progress.csv',index=False)
                    print(time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
                       split,attempt,i,len(work),partial.status.value_counts().to_dict(),flush=True)
        if any(v['status'] not in ('ok','not_listed') for v in results.values()):time.sleep(30)
    done=pd.DataFrame(list(results.values())).sort_values(['TICID','sector'])
    assert len(done)==len(files)
    done.to_csv(ROOT/f'{split}_files.csv',index=False)
    print(split,'finished',len(done),done.status.value_counts().to_dict(),flush=True)

if __name__=='__main__':run('late' if '--late' in sys.argv else 'early')
