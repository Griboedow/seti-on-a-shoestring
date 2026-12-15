"""Freeze an angular cross-match and a coherent published solution per planet.

Only scan metadata are used here. No radio hit lists are opened.
"""
import json
from pathlib import Path
import re
import hashlib
from datetime import datetime, timezone

import astropy.units as u
from astropy.coordinates import SkyCoord
import pandas as pd
import requests

ROOT=Path(__file__).resolve().parent
NET=ROOT.parent/'network'
CACHE=ROOT/'cache'
TAP='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
DEFAULT='select pl_name,hostname,hip_name,ra,dec,tran_flag,rv_flag,pl_orbper,pl_orbincl,pl_orbeccen,pl_tranmid,pl_orbtper,pl_controv_flag from ps where default_flag=1'
COLS='pl_name,hostname,hip_name,pl_refname,default_flag,tran_flag,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_tsystemref,pl_orbeccen,pl_orbeccenerr1,pl_orbeccenerr2,pl_orbincl,pl_orbinclerr1,pl_orbinclerr2,pl_orblper,pl_orblpererr1,pl_orblpererr2,pl_orbsmax,pl_orbsmaxerr1,pl_orbsmaxerr2,st_mass,st_masserr1,st_masserr2,pl_bmasse,pl_pubdate,pl_orbtper,pl_orbtpererr1,pl_orbtpererr2'
PAPERS={'55 Cnc e':'Bourrier et al. 2018','HD 189733 b':'Bonomo et al. 2017',
        'HD 219134 b':'Gillon et al. 2017','HD 219134 c':'Gillon et al. 2017',
        'HD 260655 b':'Luque et al. 2022','HD 260655 c':'Luque et al. 2022',
        'HD 97658 b':'Guo et al. 2020','TOI-2018 b':'Dai et al. 2023',
        'TOI-2443 b':'Naponiello et al. 2025','TOI-260 b':'Hobson et al. 2024'}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def query(stem,sql):
    CACHE.mkdir(exist_ok=True)
    file=CACHE/(stem+'.csv')
    if not file.exists():
        r=requests.get(TAP,params={'query':sql,'format':'csv'},timeout=120)
        r.raise_for_status()
        assert r.content.startswith(b'pl_name,hostname,')
        file.write_bytes(r.content)
    return pd.read_csv(file),dict(sql=sql,sha256=digest(file))


def main():
    m=pd.read_csv(NET/'scans.csv')
    point=m[m.on].groupby('name').agg(ra=('ra_deg','median'),dec=('dec_deg','median')).reset_index()
    default,dquery=query('default',DEFAULT)
    sky=SkyCoord(point.ra.to_numpy()*u.deg,point.dec.to_numpy()*u.deg)
    i,sep,_=SkyCoord(default.ra.to_numpy()*u.deg,default.dec.to_numpy()*u.deg).match_to_catalog_sky(sky)
    default['name']=point.name.to_numpy()[i]
    default['offset_arcsec']=sep.arcsec
    matches=default[default.offset_arcsec<=20].sort_values(['name','pl_name']).copy()
    transit=matches[matches.tran_flag==1]
    sql='select '+COLS+' from ps where pl_name in ('+','.join("'"+p+"'" for p in sorted(transit.pl_name))+')'
    planets,pquery=query('transits',sql)
    rows=[]
    for planet,label in PAPERS.items():
        link=transit[transit.pl_name==planet].iloc[0]
        assert link.hip_name.replace(' ','')==link['name']
        a=planets[(planets.pl_name==planet)&planets.pl_refname.str.contains(label,regex=False)]
        assert len(a)==1
        r=a.iloc[0].to_dict()
        ref=r.pop('pl_refname')
        r['reference']=label
        r['paper_url']=re.search(r'href=([^ ]+)',ref).group(1)
        for key in ('name','ra','dec','offset_arcsec'):
            r[key]=link[key]
        rows.append(r)
    matches.to_csv(ROOT/'matches.csv',index=False,float_format='%.12g')
    pd.DataFrame(rows).to_csv(ROOT/'orbits.csv',index=False,float_format='%.15g')
    meta=dict(tap=TAP,date_utc=datetime.now(timezone.utc).date().isoformat(),
              scans_sha256=digest(NET/'scans.csv'),default=dquery,solutions=pquery,
              pointings=len(point),default_rows=len(default),matched_rows=len(matches),
              matched_hosts=matches.hostname.nunique(),transit_rows=len(transit),
              transit_hosts=transit.hostname.nunique(),published_orbits=len(rows),
              missing=sorted(set(transit.pl_name)-set(PAPERS)))
    (ROOT/'catalogue.json').write_text(json.dumps(meta,indent=2)+'\n')
    print({k:v for k,v in meta.items() if not isinstance(v,dict)})


if __name__=='__main__':
    main()
