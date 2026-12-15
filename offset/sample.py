"""Fix ten comparisons using catalogue data alone, one per observing run."""
from catalog import *
def sample():
    tab=pd.read_csv(ROOT/'neighbours.csv')
    previous=set(pd.read_csv(ROOT.parent/'returns'/'archive.csv').source)
    use=(tab.order==1)&(abs(tab.mjd-57584.8515509259)>2)&~tab.name.isin(previous)
    out=[]
    runs=set()
    stars=set()
    for r in tab[use].sort_values(['snr','row'],ascending=[False,True]).itertuples(index=False):
        if r.name in stars or r.run in runs:continue
        stars.add(r.name)
        runs.add(r.run)
        out.append(dict(**r._asdict(),copy_hz=r.freq-COARSE))
        if len(out)==10:break
    return pd.DataFrame(out)
if __name__=='__main__':
    s=sample()
    print(s[['scan','name','snr','mjd','copy_hz']].round(5).to_string(index=False))
    s.to_csv(ROOT/'predictions.csv',index=False,float_format='%.14g')
