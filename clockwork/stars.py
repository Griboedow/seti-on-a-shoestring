"""Select independent stars based on camera, brightness and the 18 visit times."""
from schedule import ROOT,SCR,TIC,SECOND,pd
import numpy as np,sys
FAC=ROOT.parent/'facets'
sys.path.insert(0,str(FAC))

def choose():
    sample=pd.read_csv(FAC/'seasons.csv')
    excluded=set(sample.tic)|set(pd.read_csv(FAC/'exclude.csv').tic)
    rows=[]
    for r in sample[sample.tic==TIC].itertuples():
        d=pd.read_csv(ROOT.parent/'sync/cache'/f'sector_{r.sector:03d}.csv',comment='#')
        q=d[(d.Camera==r.Camera)&(d.CCD==r.CCD)&(abs(d.Tmag-r.Tmag)<=1.)&~d.TICID.isin(excluded)].copy()
        q['sector']=r.sector
        q['distance']=np.hypot((q.RA-r.RA)*np.cos(np.deg2rad(r.Dec)),q.Dec-r.Dec)
        q['cost']=((q.Tmag-r.Tmag)/.3)**2+(q.distance/4.)**2
        rows.append(q[q.distance>.08])
    df=pd.concat(rows).drop_duplicates(['TICID','sector'])
    rank=df.groupby('TICID',as_index=False).agg(count=('sector','size'),cost=('cost','mean'))
    select=rank.sort_values(['count','cost','TICID'],ascending=[False,True,True]).head(12)
    print(select,flush=True)
    out=df[df.TICID.isin(select.TICID)].sort_values(['TICID','sector']).reset_index(drop=True)
    out.to_csv(ROOT/'neighbours.csv',index=False)
    return out

def download():
    import retrieve
    old=pd.read_csv(ROOT/'neighbours.csv')
    new=pd.read_csv(ROOT/'schedule.csv')
    todo=pd.concat([old,new],ignore_index=True).rename(columns={'TICID':'tic'})
    rows=[]
    for i,r in enumerate(todo.itertuples()):
        item=retrieve.product(r)
        assert item['status'] in ['ok','not_listed'],item
        rows.append(item)
        if i%20==0:print(i,len(todo),item['status'],flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'extra_files.csv',index=False)
if __name__=='__main__':
    if '--get' in sys.argv:download()
    else:choose()
