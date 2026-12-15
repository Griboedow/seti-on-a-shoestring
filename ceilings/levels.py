"""Assign an upper level to every qualifying star before retrieving later flux."""
from pathlib import Path
import numpy as np,pandas as pd,sys,json,hashlib
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'footprints'))
from events import events

def save(x,k):
    x.to_csv(ROOT/k,index=False,lineterminator='\n',float_format='%.14g')

def run():
    x=pd.read_csv(events()).rename(columns={'TIC':'tic'})
    assert x.sector.max()<=69
    d=pd.read_csv(ROOT.parent/'footprints/visits.csv.gz')
    remove=set(pd.read_csv(ROOT.parent/'footprints/predictions.csv').tic)
    d=d[d.Tmag.between(9.,15.)&~d.tic.isin(remove)].drop_duplicates(['tic','sector'])
    arrivals=set(d.tic)
    a=x.groupby('tic').agg(n=('tic','size'),sectors=('sector','nunique'))
    a=a[(a.n>=6)&(a.sectors>=2)]
    g=x[x.tic.isin(a.index)].sort_values(['tic','amplitude','peak_time'],ascending=[True,False,True]).groupby('tic').head(3)
    v=g.groupby('tic').agg(level=('amplitude','median'),low=('amplitude','min'),high=('amplitude','max'),
        sectors_top=('sector','nunique'),short=('timescale','min'),long=('timescale','max'))
    a=a.join(v)
    a=a[a.level.between(.01,.50)&(a.short>0)&(a.long>=1.5*a.short)]
    a['spread']=(a.high-a.low)/a.level
    q=a[a.index.isin(arrivals)].reset_index().sort_values(['spread','tic']).head(512)
    q['primary']=np.arange(len(q))<12
    q['order']=np.arange(1,len(q)+1)
    def triplet(g):
        # Widely separated follow-up where possible.
        return g.iloc[np.rint(np.linspace(0,len(g)-1,min(len(g),3))).astype(int)]
    plan=pd.concat([triplet(w.sort_values('sector')) for _,w in d[d.tic.isin(q.tic)].groupby('tic')])
    plan=plan.merge(q[['tic','order']],on='tic').sort_values(['order','sector'])
    save(q,'levels.csv')
    save(plan[['tic','sector','Camera','CCD','Tmag','order']],'plan.csv')
    save(g[g.tic.isin(q.tic)],'peaks.csv')
    stats=dict(flares=len(x),stars=x.tic.nunique(),history=len(v),amplitude_width=len(a),
         eligible=int(a.index.isin(arrivals).sum()),frozen=len(q),files=len(plan),
         primary_files=int(plan.order.le(12).sum()),three_sectors=int((plan.groupby('tic').size()==3).sum()))
    print(stats)
    print(q.head(12).round(5).to_string(index=False))
    (ROOT/'counts.json').write_text(json.dumps(stats,indent=2)+'\n',newline='\n')
if __name__=='__main__':run()
