"""Count independent ESPRESSO visits for the brightest HARPS target in the prior sample."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'doppler'))
from catalog import ESO,read,pd,np

def run():
    stars=pd.read_csv(ROOT.parent/'doppler/stars.csv')
    harps=pd.read_csv(ROOT.parent/'doppler/visits.csv')
    # Primary selection requires many nights and very high total photon weight.
    harps['night']=np.floor(harps.t_min-.5).astype(int)
    totals=harps.assign(weight=harps.snr**2).groupby('hostname').agg(nights=('night','nunique'),
         total=('weight','sum'),exposures=('night','size')).sort_values('total',ascending=False)
    host=totals[totals.nights>=100].index[0]
    assert host=='HD 39091'
    totals.to_csv(ROOT/'hosts.csv')
    s=stars[stars.hostname==host].iloc[0]
    rad=.03/np.cos(np.deg2rad(s.dec))
    q=("SELECT dp_id,target_name,obs_id,proposal_id,s_ra,s_dec,t_min,t_exptime,snr,em_res_power,em_min,em_max,access_estsize,obs_collection "
       "FROM ivoa.ObsCore WHERE instrument_name='ESPRESSO' AND dataproduct_type='spectrum' "
       f"AND s_ra BETWEEN {s.ra-rad:.7f} AND {s.ra+rad:.7f} AND s_dec BETWEEN {s.dec-.03:.7f} AND {s.dec+.03:.7f}")
    whole=read(SCR/'box.csv',ESO,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=10000))
    whole['arcsec']=np.hypot((whole.s_ra-s.ra)*np.cos(np.deg2rad(s.dec)),whole.s_dec-s.dec)*3600
    d=whole[whole.arcsec<90.].copy()
    d['hostname']=host
    d['night']=np.floor(d.t_min-.5).astype(int)
    d=d.sort_values(['night','snr','t_min','dp_id'],ascending=[True,False,True,True])
    d.to_csv(ROOT/'visits.csv',index=False)
    print(d.groupby(['target_name','obs_collection']).agg(exposures=('night','size'),nights=('night','nunique'),
         separation=('arcsec','max'),snr=('snr','median'),resolution=('em_res_power','median'),
         volume_mb=('access_estsize',lambda x:x.sum()/1.e3)).round(2).to_string())
    d=d[(d.obs_collection=='ESPRESSO')&(d.snr>=30)&(d.em_res_power>=100000)&(d.em_min<4.96e-7)&(d.em_max>6.85e-7)]
    a=d.drop_duplicates('night')
    a.to_csv(ROOT/'selection.csv',index=False)
    print(len(a),a.access_estsize.sum()/1.e6)
    print(np.histogram(((a.t_min+2400000.5-s.pl_tranmid)/s.pl_orbper)%1,bins=np.linspace(0,1,13))[0])
if __name__=='__main__':run()
