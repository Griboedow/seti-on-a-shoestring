"""Independent ESO archive look-up of the three most promising optical periodicities."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'doppler'))
from catalog import read,ESO,pd,np

def run():
    tested=pd.read_csv(ROOT.parent/'teeth'/'checked.csv')
    sel=tested[tested.adjusted_48<1.].copy()
    assert len(sel)==sel.planet.nunique()==3
    target=sel.merge(pd.read_csv(ROOT.parent/'doppler'/'orbits.csv'),left_on='planet',right_on='pl_name')
    assert len(target)==3
    parts=[]
    for k,star in enumerate(target.itertuples()):
        rad=.03/np.cos(np.deg2rad(star.dec))
        q=("SELECT dp_id,target_name,obs_id,proposal_id,s_ra,s_dec,t_min,t_exptime,snr,em_res_power,em_min,em_max,access_estsize,obs_collection "
           "FROM ivoa.ObsCore WHERE instrument_name='ESPRESSO' AND dataproduct_type='spectrum' "
           f"AND s_ra BETWEEN {star.ra-rad:.7f} AND {star.ra+rad:.7f} AND s_dec BETWEEN {star.dec-.03:.7f} AND {star.dec+.03:.7f}")
        a=read(SCR/f'box{k}.csv',ESO,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=10000))
        a['hostname']=star.hostname
        a['arcsec']=np.hypot((a.s_ra-star.ra)*np.cos(np.deg2rad(star.dec)),a.s_dec-star.dec)*3600
        parts.append(a[a.arcsec<90.])
    visits=pd.concat(parts,ignore_index=True)
    visits.to_csv(ROOT/'visits.csv',index=False)
    print(visits.groupby(['hostname','obs_collection']).agg(n=('dp_id','size'),sep=('arcsec','max'),sn=('snr','median'),res=('em_res_power','median'),mb=('access_estsize','median')).to_string())
    print(visits.groupby(['hostname','target_name']).size().nlargest(18).to_string())

if __name__=='__main__':run()

def select():
    raw=pd.read_csv(ROOT/'visits.csv')
    chosen=raw[(raw.arcsec<10)&(raw.snr>=4.)&(raw.em_res_power>=100000.)&
        (raw.em_min<4.96e-7)&(raw.em_max>6.85e-7)&(raw.obs_collection=='ESPRESSO')].copy()
    chosen['night']=np.floor(chosen.t_min-.7).astype(int)
    sel=(chosen.sort_values(['hostname','night','snr','dp_id'],ascending=[True,True,False,True])
          .drop_duplicates(['hostname','night']).copy())
    sel.to_csv(ROOT/'selection.csv',index=False)
    print(sel.groupby('hostname').agg(n=('night','size'),t0=('t_min','min'),t1=('t_min','max'),
        snr=('snr','median'),GB=('access_estsize',lambda x:x.sum()/1.e6)))
    x=pd.read_csv(ROOT.parent/'teeth'/'checked.csv')
    x=x[x.adjusted_48<1.].sort_values('adjusted_48').copy()
    x['host']=x.planet.str.rsplit(' ',n=1).str[0]
    x['available']=x.host.isin(sel.hostname.unique())
    x.to_csv(ROOT/'predictions.csv',index=False)
    print(x[['planet','q','phi','available']])
if __name__=='__main__':select()
