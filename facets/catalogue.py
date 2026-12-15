"""Match transiting planets to two-minute TESS schedules without requesting photometry."""
from pathlib import Path
import numpy as np,pandas as pd,requests,hashlib,json,sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
SYNC=ROOT.parent/'sync'
TAP='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
QUERY="""select pl_name,hostname,tic_id,ra,dec,pl_orbper,pl_orbpererr1,pl_orbpererr2,
pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_ratdor,pl_orbsmax,st_rad,pl_orbincl,pl_orbeccen,
pl_trandur,pl_trandep,pl_rade,st_teff,sy_tmag,sy_dist from pscomppars
where tran_flag=1 and pl_orbper between 0.6 and 14.0 and tic_id is not null"""

def sample():
    p=SCR/'catalogue.csv'
    if not p.exists():
        r=requests.get(TAP,params=dict(query=QUERY,format='csv'),timeout=(15,120))
        r.raise_for_status()
        assert 'pl_tranmid' in r.text[:600],r.text[:150]
        p.write_bytes(r.content)
    (ROOT/'source.json').write_text(json.dumps(dict(url=TAP,query=QUERY,sha256=hashlib.sha256(p.read_bytes()).hexdigest()),indent=2))
    q=pd.read_csv(p)
    q['tic']=q.tic_id.str.extract(r'(\d+)').astype('Int64')
    print('Planets with ID',len(q),flush=True)
    q['aR']=q.pl_ratdor.fillna(q.pl_orbsmax*149597870.7/(q.st_rad*695700))
    q['incl']=q.pl_orbincl.fillna(90.)
    q['period_sigma']=np.maximum(q.pl_orbpererr1,abs(q.pl_orbpererr2))
    q['time_sigma']=np.maximum(q.pl_tranmiderr1,abs(q.pl_tranmiderr2))
    q['clock_sigma']=np.hypot(q.time_sigma,np.maximum(abs(q.pl_tranmid-2458325.),abs(q.pl_tranmid-2460940.))*q.period_sigma/q.pl_orbper)
    q['width']=np.arcsin(1/q.aR)/np.pi*q.pl_orbper
    seen={261136679,71038757}
    for path in sorted(SYNC.glob('manifest_*.csv')):seen.update(pd.read_csv(path).TICID.dropna().astype(int))
    for path in (ROOT.parent/'echoes').glob('*manifest.csv'):seen.update(pd.read_csv(path).archive_tic.dropna().astype(int))
    seen.update(pd.read_csv(ROOT.parent/'transits/tess_files.csv').tic.dropna().astype(int))
    pd.DataFrame({'tic':sorted(seen)}).to_csv(ROOT/'exclude.csv',index=False)
    keep=(~q.tic.isin(seen))&q.aR.between(3.2,80)&q.incl.between(70,110)&(q.clock_sigma<.15*q.width)
    keep&=(q.pl_orbeccen.fillna(0.)<=.1)&q.pl_trandur.between(.25,12.)&q.pl_rade.between(.25,28.)
    subset=q[keep].copy()
    print('Cuts',len(subset),subset.tic.nunique(),flush=True)
    return subset

def get_times():
    a=sample()
    frames=[]
    for sector in range(1,97):
        f=SYNC/'cache'/f'sector_{sector:03}.csv'
        if not f.exists():
            sys.path.insert(0,str(SYNC))
            from metadata import tess
            tess()
        x=pd.read_csv(f,comment='#')
        x=x[x.TICID.isin(a.tic)].copy()
        x['sector']=sector
        frames.append(x.rename(columns={'TICID':'tic'}))
    q=pd.concat(frames,ignore_index=True)
    q=q.drop_duplicates(['tic','sector'])
    summary=q.groupby('tic',as_index=False).agg(tmag=('Tmag','median'),n=('sector','size'),t0=('sector','min'),t1=('sector','max'))
    a=a.merge(summary)
    labels=pd.crosstab(pd.cut(a.n,[0,3,5,7,9,15,96]),pd.cut(a.tmag,[0,8,10,12,14,20]))
    print(labels.to_string())
    print('6+ sectors T<13, planets and stars',len(a[(a.n>=6)&(a.tmag<13)]),a[(a.n>=6)&(a.tmag<13)].tic.nunique())
    print('Files',len(q[q.tic.isin(a[(a.n>=6)&(a.tmag<13)].tic)]))
    print(a[a.n>=6].sort_values('tmag')[['pl_name','pl_orbper','aR','n','tmag','t0','t1']].head(15).round(3).to_string(index=False))
    a.to_csv(SCR/'available.csv',index=False)
    q.to_csv(SCR/'pointings.csv',index=False)

def select():
    a=pd.read_csv(SCR/'available.csv')
    d=a[(a.n>=6)&(a.tmag<13.)].sort_values(['tic','pl_orbper']).copy()
    d.to_csv(ROOT/'planets.csv',index=False)
    x=pd.read_csv(SCR/'pointings.csv').sort_values(['tic','sector'])
    x=x[x.tic.isin(d.tic)].copy()
    x['split']=np.where(x.groupby('tic').cumcount()<x.groupby('tic').sector.transform('size')//2,'early','late')
    x.to_csv(ROOT/'seasons.csv',index=False)
    p=SCR/'all.csv'
    query='select pl_name,tic_id,pl_tranmid,pl_orbper,pl_trandur from pscomppars where tran_flag=1 and tic_id is not null'
    if not p.exists():
        r=requests.get(TAP,params=dict(query=query,format='csv'),timeout=(15,120))
        r.raise_for_status()
        assert 'pl_tranmid' in r.text[:600],r.text[:150]
        p.write_bytes(r.content)
    b=pd.read_csv(p)
    b['tic']=b.tic_id.str.extract(r'(\d+)').astype('Int64')
    b=b[b.tic.isin(d.tic)].copy()
    assert set(d.pl_name)<=set(b.pl_name)
    b.sort_values(['tic','pl_orbper']).to_csv(ROOT/'mask.csv',index=False)
    (ROOT/'mask_source.json').write_text(json.dumps(dict(url=TAP,query=query,sha256=hashlib.sha256(p.read_bytes()).hexdigest()),indent=2))
    print('Sample',len(d),d.tic.nunique(),'masks',len(b),b.isna().sum().to_dict(),x.split.value_counts().to_dict())
if __name__=='__main__':get_times();select()
