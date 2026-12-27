"""Public observation times, including null queries. No flux selection."""
import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.table import Table

HERE = Path(__file__).resolve().parent
SCR = HERE/'scratch'
SCR.mkdir(exist_ok=True)
TAP = 'https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync'
IRSA = 'https://irsa.ipac.caltech.edu/'
# MJD ranges padded beyond the K2 dips or the accepted WISE scans.
TARGETS = {'HD': (234.276, -19.143,57990,58080), 'LHS': (91.37515,60.81940,55268,60372)}
COLUMNS = dict(swiftmastr=('start_time','stop_time','obs_segment'),
               swiftuvlog=('start_time','stop_time','obsid'),
               xmmmaster=('time','end_time','pno'),
               chanmaster=('time',None,'exposure'),
               numaster=('time','end_time','exposure_a'),
               nicermastr=('time','end_time','exposure'),
               intscw=('start_date','end_date','good_omc'))


def download(url,params,key):
    link = requests.Request('GET',url,params=params).prepare().url
    path = SCR/(key+'-'+sha256(link.encode()).hexdigest()[:10])
    if not path.exists():
        r = requests.get(url, params=params,timeout=(15,120))
        r.raise_for_status()
        if url==TAP:
            assert b'name="QUERY_STATUS" value="OK"' in r.content, r.text[-280:]
            assert b'OVERFLOW' not in r.content
        elif url.endswith('SIA'):
            assert r.content.startswith(b's_ra,')
        else:
            assert b'RowsRetrieved' in r.content
        path.write_bytes(r.content)
    b = path.read_bytes()
    return b,dict(key=key,url=link,sha256=sha256(b).hexdigest())


def pointings(item):
    star,source = item
    ra,dec,first,last = TARGETS[star]
    begin,end,extra = COLUMNS[source]
    radius = 4 if source=='intscw' else .5
    requested = ','.join(['ra','dec',begin]+([end] if end else [])+[extra])
    stop = f'({end}>={first} OR {end} IS NULL)' if end else f'{begin}>={first-10}'
    q = (f"SELECT {requested} FROM {source} WHERE "
         f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{radius})) "
         f"AND {begin}<={last} AND {stop}")
    k = star+'_'+source
    raw,meta = download(TAP,dict(LANG='ADQL',REQUEST='doQuery',QUERY=q), k)
    t = Table.read(io.BytesIO(raw), format='votable').to_pandas()
    print(k,len(t),flush=True)
    rows=[]
    for _,r in t.iterrows():
        a = float(r[begin])
        b = float(r[end]) if end else np.nan
        assumed = not np.isfinite(b) or b<=a
        if assumed:
            b = a+max(1.,float(r[extra])/86400 if source=='chanmaster' else 1.)
        rows.append(dict(key=k,star=star,mission=source,ra=r.ra,dec=r.dec,start=a,end=b,
                         inferred=assumed,extra=r[extra]))
    return dict(meta,rows=len(t),radius_deg=radius),rows


def infrared():
    q = dict(catalog='neowiser_p1bs_psd',spatial='cone',radius=12,radunits='arcsec',
             objstr='234.276 -19.143',outfmt='1',selcols='ra,dec,mjd,scan_id,frame_num,qual_frame,sso_flg')
    raw,g = download(IRSA+'cgi-bin/Gator/nph-query',q,'HD_neowise')
    t = Table.read(io.BytesIO(raw),format='ascii.ipac').to_pandas()
    t = t[['ra','dec','mjd','scan_id','frame_num','qual_frame','sso_flg']].sort_values('mjd')
    t.to_csv(HERE/'neowise.csv',index=False)
    q = dict(POS='circle 234.276 -19.143 0.0034',RESPONSEFORMAT='CSV',TIME='57990 58080')
    raw,s = download(IRSA+'SIA',q,'HD_images')
    # The trailing cloud_access JSON field can contain unescaped commas.
    rows = list(csv.DictReader(io.StringIO(raw.decode())))
    keep = ['obs_collection','instrument_name','obs_id','energy_bandpassname','t_min','t_max']
    images = pd.DataFrame([{k:r[k] for k in keep} for r in rows if r['dataproduct_subtype']=='science'],
                          columns=keep).drop_duplicates()
    images.to_csv(HERE/'images.csv',index=False)
    print('IRSA source records',len(t),'indexed rows',len(rows),'science',len(images),flush=True)
    return [dict(g,rows=len(t),radius_deg=12/3600),dict(s,rows=len(rows),radius_deg=.0034)]


if __name__=='__main__':
    items = [(star,src) for star in TARGETS for src in COLUMNS]
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(pointings,items))
    manifest = [m for m,_ in results]+infrared()
    pd.DataFrame(manifest).to_csv(HERE/'queries.csv',index=False)
    out = pd.DataFrame([r for _,g in results for r in g]).sort_values(['key','start'])
    out.to_csv(HERE/'pointings.csv',index=False,float_format='%.14g')
