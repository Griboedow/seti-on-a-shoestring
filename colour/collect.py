"""Independent DR1 observations of control M dwarfs, limited to 18 exposures per band and star."""
from pathlib import Path
import numpy as np,pandas as pd,requests,io,csv,hashlib,time,json,sys
from astropy.io import fits
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://irsa.ipac.caltech.edu/SIA'
ID='1005873614080407296'
def now():return datetime.now(timezone.utc).isoformat(timespec='seconds')
def stars():
    p=ROOT/'targets.csv'
    if p.exists():return pd.read_csv(p,dtype={'id':str})
    d=pd.read_csv(ROOT.parent/'shortwave'/'hosts'/'scores.csv',dtype={'id':str}).copy()
    d['jk']=d.Jmag-d.Ksmag
    d['mk']=d.MG-d.GK
    d['latitude']=d.beta.abs()
    t=d[d.id==ID].iloc[0]
    d['d2']=sum(((d[k]-t[k])/s)**2 for k,s in [('bp_rp',.15),('jk',.07),('mk',.45),('Ksmag',.60),('latitude',35)])
    g=d[d.primary&(d.Ksmag>7.5)&(d.mu<1.6)].nsmallest(20,'d2')
    q=pd.concat([d[d.id==ID],g])[['id','RA_ICRS','DE_ICRS','pmRA','pmDE','Plx','Jmag','Ksmag','e_Ksmag',
            'bp_rp','jk','mk','beta','d2']].reset_index(drop=True)
    q['ra25']=q.RA_ICRS+9.85*q.pmRA/(3.6e6*np.cos(np.deg2rad(q.DE_ICRS)))
    q['dec25']=q.DE_ICRS+9.85*q.pmDE/3.6e6
    q.to_csv(p,index=False)
    return q
def session():
    s=requests.Session()
    s.headers['User-Agent']='SETI-on-a-Shoestring/1.0 (SPHEREx controls, github.com/Griboedow/seti-on-a-shoestring)'
    return s
def select(s,t):
    p=SCR/(t.id+'.csv')
    if not p.exists():
        r=s.get(URL,params=dict(COLLECTION='spherex_dr1',POS=f'circle {t.ra25:.8f} {t.dec25:.8f} 0.00002',
                    RESPONSEFORMAT='CSV'),timeout=(15,120))
        r.raise_for_status()
        assert r.content.startswith(b's_ra,')
        p.write_bytes(r.content)
        time.sleep(4)
    rows=[]
    for z in csv.DictReader(p.open(encoding='utf-8')):
        det=int(z['energy_bandpassname'][-1])
        if det not in (5,6):continue
        u=z['access_url']
        assert u.startswith('https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/level2/')
        rows.append(dict(id=t.id,det=det,mjd=float(z['t_min']),obs_id=z['obs_id'],url=u))
    df=pd.DataFrame(rows).drop_duplicates(['obs_id','det']).sort_values(['det','mjd'])
    choose=[]
    for _,g in df.groupby('det'):
        # Sample across both scans without selecting by brightness or flag.
        choose.append(g.iloc[np.rint(np.linspace(0,len(g)-1,min(len(g),18))).astype(int)])
    return pd.concat(choose)
def plan():
    p=ROOT/'selection.csv'
    if p.exists():return pd.read_csv(p,dtype={'id':str})
    s=session()
    rows=[]
    for t in stars().iloc[1:].itertuples():
        for trial in range(3):
            try:
                q=select(s,t);rows.append(q);print(now(),t.id,len(q),flush=True);break
            except Exception:
                if trial==2:raise
                time.sleep(50)
    df=pd.concat(rows).reset_index(drop=True)
    df['key']=['cal%04d'%i for i in df.index]
    df.to_csv(p,index=False)
    return df
def file_for(r):return SCR/(r.key+'.fits')
def retrieve(s,r,t):
    p=file_for(r)
    if p.exists():return
    resp=s.get(r.url,params={'center':f'{t.ra25:.8f},{t.dec25:.8f}','size':'.095'},timeout=(15,120))
    resp.raise_for_status()
    raw=resp.content
    assert len(raw)<8_000_000 and raw.startswith(b'SIMPLE')
    with fits.open(io.BytesIO(raw)) as f:
        assert abs(f['IMAGE'].header['MJD-BEG']-r.mjd)<1.e-4
        assert f['EPSF'].data['EPSF'].ndim==3 and f['IMAGE'].data.shape==f['FLAGS'].data.shape
    p.with_suffix('.json').write_text(json.dumps(dict(key=r.key,url=resp.url,sha256=hashlib.sha256(raw).hexdigest(),size=len(raw))))
    p.with_suffix('.tmp').write_bytes(raw)
    p.with_suffix('.tmp').replace(p)
    print(now(),r.key,r.id,len(raw),flush=True)
def main():
    q=plan()
    if '--plan' in sys.argv:return
    c=stars().set_index('id')
    s=session()
    for rep in range(3):
        for r in q.itertuples():
            if file_for(r).exists():continue
            if '--campaign' in sys.argv and datetime.now(timezone.utc)>datetime(2026,12,16,0,0,tzinfo=timezone.utc):return
            try:retrieve(s,r,c.loc[r.id])
            except Exception as e:
                print(now(),r.key,'ERROR',type(e).__name__,str(e)[:110],flush=True)
                time.sleep(30)
                if isinstance(e,requests.HTTPError) and e.response.status_code in (403,429,503):time.sleep(180)
            time.sleep(7)
    meta=[json.loads(file_for(r).with_suffix('.json').read_text()) for r in q.itertuples() if file_for(r).exists()]
    pd.DataFrame(meta).to_csv(ROOT/'manifest.csv',index=False)
    print('Complete',len(meta),len(q),flush=True)
if __name__=='__main__':main()
