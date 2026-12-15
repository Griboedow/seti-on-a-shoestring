"""Find bright K2 targets with confirmed transiting planets."""
from pathlib import Path
import pandas as pd
import requests,io

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
QUERY="""select pl_name,epic_hostname,k2_campaigns,sy_kepmag,sy_gaiamag,sy_tmag,
    pl_orbper,pl_tranmid,pl_trandur,pl_trandep,pl_ratror,disposition
    from k2pandc where default_flag=1 and tran_flag=1 and pl_orbper between 0.5 and 25
    and (sy_kepmag between 8.6 and 10.4 or sy_gaiamag between 8.6 and 10.4)"""

if __name__=='__main__':
    r=requests.get(URL,params=dict(query=QUERY,format='csv'),timeout=80)
    if not r.ok: print(r.text[:580])
    r.raise_for_status()
    df=pd.read_csv(io.BytesIO(r.content))
    print(len(df),df.disposition.value_counts())
    df.to_csv(ROOT/'archive.csv',index=False)
    print(df[df.disposition.str.lower().str.contains('confirm')].sort_values('sy_kepmag').to_string(index=False)[:3800])
