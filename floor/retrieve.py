"""One local comparison ensemble across three WISE mission phases."""
from pathlib import Path
import numpy as np
import pandas as pd
import requests,time,io,hashlib,gzip,json
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://irsa.ipac.caltech.edu/TAP/sync'
R,D=91.37515254236,60.81940106397
TABLES={'four':'allsky_4band_p1bs_psd','three':'allsky_3band_p1bs_psd','neo':'neowiser_p1bs_psd'}
DTYPE={'cc_flags':str,'moon_masked':str,'scan_id':str}
def save(d,k):
    d.to_csv(ROOT/k,index=False,lineterminator='\n',float_format='%.14g')

def tap(query,coord=None):
    data=dict(REQUEST='doQuery',LANG='ADQL',QUERY=query,MAXREC=100000,FORMAT='csv')
    files=None
    buf=b''
    if coord is not None:
        data['UPLOAD']='pos,param:table'
        buf=coord.to_csv(index=False,float_format='%.10f',lineterminator='\n').encode()
        files={'table':('coordinates.csv',buf,'text/csv')}
    key=hashlib.sha256(query.encode()+buf).hexdigest()
    path=SCR/(key[:16]+'.csv.gz')
    if not path.exists():
        for j in range(5):
            try:
                time.sleep(2+15*j)
                r=requests.post(URL,data=data,files=files,timeout=(22,200))
                if r.status_code==400:
                    raise ValueError(r.text[:400])
                r.raise_for_status()
                assert r.content.startswith(b'ra,'),r.content[:240]
                path.write_bytes(gzip.compress(r.content,mtime=0))
                break
            except requests.RequestException:
                if j==4:
                    raise
    raw=gzip.decompress(path.read_bytes())
    d=pd.read_csv(io.BytesIO(raw),dtype=DTYPE)
    assert len(d)<100000
    return d,dict(query=key,rows=len(d),sha256=hashlib.sha256(raw).hexdigest())

def field():
    q=("SELECT ra,dec,designation,w1mpro,w2mpro,w2sigmpro,w2rchi2,ext_flg,cc_flags,nb "
       f"FROM allwise_p3as_psd WHERE CONTAINS(POINT(ra,dec),CIRCLE({R},{D},3.0))=1 "
       "AND w2mpro BETWEEN 7.2 AND 8.4")
    d,meta=tap(q)
    d['angle']=np.degrees(np.arccos(np.clip(np.sin(np.radians(d.dec))*np.sin(np.radians(D))+
              np.cos(np.radians(d.dec))*np.cos(np.radians(D))*np.cos(np.radians(d.ra-R)),-1.,1.)))
    u=d[(d.angle>.01)&(d.cc_flags.str[1]=='0')&(d.ext_flg==0)&(d.nb==1)&(d.w2rchi2<2)&
        (d.w2sigmpro>0)].sort_values(['angle','designation']).head(256).copy()
    print(len(d),len(u),'controls',flush=True)
    u.insert(0,'star',np.arange(1,len(u)+1))
    save(u,'controls.csv')
    return u,meta

def run(band=2, folder=ROOT):
    assert band in (1,2)
    if band==2:
        u,meta=field()
    else:
        u=pd.read_csv(ROOT/'controls.csv')
        meta=pd.read_csv(ROOT/'files.csv').iloc[0].to_dict()
    coords=u[['star','ra','dec']].copy()
    coords.loc[-1]=[0,R,D]
    coords=coords.sort_values('star').reset_index(drop=True)
    coords['star']=coords.star.astype(int)
    info=[dict(meta,run='field')]
    for name,table in TABLES.items():
        x=coords.copy()
        dt=3.25 if name=='neo' else -5.6
        x.loc[0,'ra']+=dt*.290189/3600/np.cos(np.radians(D))
        x.loc[0,'dec']-=dt*.788782/3600
        x=x.rename(columns={'ra':'ra_in','dec':'dec_in','star':'idx_in'})
        q=(f"SELECT ra,dec,mjd,scan_id,frame_num,cc_flags,moon_masked,qual_frame,sso_flg,"
           f"w2mpro,w2sigmpro,w2sat,w2rchi2,TAP_UPLOAD.pos.idx_in FROM {table} WHERE "
           "CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.0016666667))=1")
        if band==1: q=q.replace('w2','w1')
        for i in range(0,len(x),48):
            d,m=tap(q,x.iloc[i:i+48])
            print(name,i,len(d),flush=True)
            info.append(dict(run=name,**m))
    save(pd.DataFrame(info),folder/'files.csv')

if __name__=='__main__':
    run()
