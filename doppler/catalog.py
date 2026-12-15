"""Build a public ESO HARPS visit list with a transiting-planet ephemeris."""
import requests,numpy as np,pandas as pd,sys,io,time,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
NASA='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
ESO='https://archive.eso.org/tap_obs/sync'
NAMES=['HD 189733 b','HD 209458 b','55 Cnc e','K2-18 b','LHS 1140 b','LHS 1140 c','GJ 1214 b',
       'GJ 436 b','GJ 3470 b','GJ 1132 b','HD 97658 b','pi Men c','HD 219134 b','HD 219134 c',
       'WASP-76 b','WASP-121 b','GJ 9827 b','GJ 9827 d','HD 3167 b','HD 3167 c','HD 15337 b',
       'WASP-69 b','WASP-107 b','L 98-59 b','L 98-59 c','L 98-59 d','HD 110067 b','TOI-700 d',
       'HD 213885 b','HD 21749 b','GJ 486 b','WASP-18 b','HD 63433 b','WASP-49 b','HAT-P-11 b']
def read(p,url,params):
    if not p.exists():
        r=requests.get(url,params=params,timeout=(20,180))
        r.raise_for_status()
        if 'error' in r.text[:50].lower() or r.text[:1]=='<':raise ValueError(r.text[:350])
        p.write_bytes(r.content)
    return pd.read_csv(p)
def make():
    cols='pl_name,hostname,ra,dec,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_orbsmax,pl_orbincl,pl_orbeccen,st_radv,st_mass,sy_dist,sy_vmag,sy_pmra,sy_pmdec'
    q='select '+cols+' from pscomppars where pl_name in ('+','.join("'"+k+"'" for k in NAMES)+')'
    d=read(ROOT/'stars.csv',NASA,{'query':q,'format':'csv'})
    hosts=d.drop_duplicates('hostname')
    print(len(d),'planets',len(hosts),'hosts',flush=True)
    records=[]
    for i in range(0,len(hosts),3):
        part=hosts.iloc[i:i+3]
        coords=[f"1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{r.ra:.7f},{r.dec:.7f},0.025))" for r in part.itertuples()]
        query=("SELECT dp_id,target_name,obs_id,proposal_id,s_ra,s_dec,t_min,t_exptime,snr,em_res_power,em_min,em_max,access_estsize "
               "FROM ivoa.ObsCore WHERE instrument_name='HARPS' AND dataproduct_type='spectrum' AND obs_collection='HARPS' AND ("+' OR '.join(coords)+")")
        p=SCR/f'part{i}.csv'
        try:
            v=read(p,ESO,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query,MAXREC=50000))
        except Exception as e:
            print('Retrying via individual coordinate boxes',i,str(e)[:50],flush=True)
            v=rectangles(part)
        for star in part.itertuples():
            sep=np.hypot((v.s_ra-star.ra)*np.cos(np.deg2rad(star.dec)),v.s_dec-star.dec)*3600
            x=v[sep<90].copy()
            x['hostname']=star.hostname
            x['arcsec']=sep.loc[x.index]
            print(star.hostname,len(x),x.t_min.astype(int).nunique(),round(x.snr.median(),1),flush=True)
            records.append(x)
        if i+3<len(hosts):time.sleep(2)
    m=pd.concat(records,ignore_index=True)
    m.to_csv(ROOT/'visits.csv',index=False)
    print('Total',len(m),'visits',m.dp_id.nunique(),'unique IDs',flush=True)
def rectangles(part):
    results=[]
    for z in part.itertuples():
        rad=.03/np.cos(np.deg2rad(z.dec))
        q=("SELECT dp_id,target_name,obs_id,proposal_id,s_ra,s_dec,t_min,t_exptime,snr,em_res_power,em_min,em_max,access_estsize "
           "FROM ivoa.ObsCore WHERE instrument_name='HARPS' AND dataproduct_type='spectrum' AND obs_collection='HARPS' "
           f"AND s_ra BETWEEN {z.ra-rad:.7f} AND {z.ra+rad:.7f} AND s_dec BETWEEN {z.dec-.03:.7f} AND {z.dec+.03:.7f}")
        p=SCR/f'box{z.Index}.csv'
        if not p.exists():time.sleep(2)
        results.append(read(p,ESO,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=10000)))
        print('Box',z.hostname,len(results[-1]),flush=True)
    return pd.concat(results,ignore_index=True)
if __name__=='__main__':
    if '--boxes' in sys.argv:
        stars=pd.read_csv(ROOT/'stars.csv').drop_duplicates('hostname')
        for i in range(0,len(stars),3):
            if not (SCR/f'part{i}.csv').exists():
                rectangles(stars.iloc[i:i+3]).to_csv(SCR/f'part{i}.csv',index=False)
    make()
