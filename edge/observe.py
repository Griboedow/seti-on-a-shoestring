"""Fetch DR1 cutouts for an independent sample, using the existing pixel fit."""
from pathlib import Path
import sys,time,csv,json,traceback
import numpy as np
import pandas as pd
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'colour'))
import collect,photometry

# Keep all downloads and intermediate files separate from the first study.
collect.SCR=SCR
stars=pd.read_csv(ROOT/'targets.csv',dtype={'id':str}).set_index('id')

def deadline():
    return '--campaign' in sys.argv and datetime.now(timezone.utc)>=datetime(2026,12,16,0,0,tzinfo=timezone.utc)

def plan(session):
    file=ROOT/'selection.csv'
    if file.exists():return pd.read_csv(file,dtype={'id':str})
    rows=[]
    for i,t in enumerate(stars.reset_index().itertuples()):
        if deadline():return
        for rep in range(4):
            try:
                # The earlier selector caches all returned SIA rows before subsampling.
                collect.select(session,t)
                break
            except Exception:
                if rep==3:raise
                time.sleep(45*(rep+1))
        obs={}
        with (SCR/(t.id+'.csv')).open(encoding='utf-8') as f:
            for z in csv.DictReader(f):
                if z['energy_bandpassname'][-1]!='6':continue
                url=z['access_url']
                assert url.startswith('https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/level2/')
                row=dict(id=t.id,det=6,release='dr1',mjd=float(z['t_min']),obs_id=z['obs_id'],url=url)
                obs.setdefault(z['obs_id'],row)
        lst=sorted(obs.values(),key=lambda x:x['mjd'])
        keep=np.rint(np.linspace(0,len(lst)-1,min(len(lst),22))).astype(int)
        for j,k in enumerate(keep):
            rows.append(dict(**lst[k],key=f'edge{i:02}_{j:02}'))
        print(collect.now(),t.id,len(lst),len(keep),flush=True)
    table=pd.DataFrame(rows)
    assert table.key.is_unique and not table.duplicated(['id','obs_id']).any()
    table.to_csv(file,index=False,lineterminator='\n')
    return table

def main():
    s=collect.session()
    q=plan(s)
    if q is None or '--plan' in sys.argv:return
    loc=SCR/'fits'
    loc.mkdir(exist_ok=True)
    for rep in range(3):
        for r in q.itertuples():
            if deadline():return
            out=loc/(r.key+'.json')
            if out.exists():continue
            t=stars.loc[r.id]
            fetch=not collect.file_for(r).exists()
            try:
                collect.retrieve(s,r,t)
                frame=photometry.measure(r,t)
                out.with_suffix('.tmp').write_text(json.dumps(frame))
                out.with_suffix('.tmp').replace(out)
            except Exception as e:
                print(collect.now(),r.key,'ERROR',type(e).__name__,str(e)[:95],flush=True)
                traceback.print_exc()
                time.sleep(40)
                if getattr(getattr(e,'response',None),'status_code',0) in (403,429,503):time.sleep(180)
            if fetch:time.sleep(8)
    tables={'manifest':[collect.file_for(r).with_suffix('.json') for r in q.itertuples()],
             'photometry':[loc/(r.key+'.json') for r in q.itertuples()]}
    for name,paths in tables.items():
        tab=pd.DataFrame([json.loads(p.read_text()) for p in paths if p.exists()])
        tab.to_csv(ROOT/(name+'.csv'),index=False,lineterminator='\n')
        print(collect.now(),name,len(tab),len(q),flush=True)

if __name__=='__main__':main()
