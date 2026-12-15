"""Fetch only the 8 preselected stars, two epochs and two comparison scans each."""
from observe import *
from datetime import datetime,timezone
import sys,time,json,hashlib,requests,traceback
from urllib3.util.retry import Retry
sys.path.insert(0,str(ROOT.parent/'offcheck'))
import remote_h5
REMOTE=SCR/'ranges'
REMOTE.mkdir(exist_ok=True)
API='https://seti.berkeley.edu/opendata/api/query-files'
requests_session=requests.Session()
requests_session.mount('https://',requests.adapters.HTTPAdapter(max_retries=Retry(total=4,backoff_factor=2,
                         status_forcelist=[429,500,502,503,504])))
snap=pd.read_csv(NETWORK/'scans.csv')
ref=pd.read_csv(ROOT/'directions.csv')
forecast=pd.read_csv(ROOT/'predictions.csv')

def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')

def get_record(i):
    name=snap.name.loc[i]
    path=SCR/(name+'.json')
    if not path.exists():
        r=requests_session.get(API,params={'target':name},timeout=(12,75))
        r.raise_for_status()
        assert 'data' in r.json()
        path.write_bytes(r.content)
        time.sleep(.45)
    a=[x for x in json.loads(path.read_bytes())['data'] if x['target']==name and x['telescope']=='GBT'
       and abs(float(x['mjd'])-snap.mjd.loc[i])*86400<1.1 and x['url'].endswith('gpuspec.0000.h5')]
    if not a:
        return None
    x=max(a,key=lambda z:z['size'])
    return dict(url=x['url'],bytes=x['size'],md5=x['md5sum'])

def bind():
    out=[]
    for r in forecast.itertuples():
        for label,target,start,rate in [('early',r.early_scan,r.hz,r.drift),('late',r.late_scan,r.late_hz,r.late_rate)]:
            others=ref[ref.scan==target].other
            chosen=sorted(others,key=lambda x:(abs(snap.mjd.loc[x]-snap.mjd.loc[target]),x))[:2]
            for j,i in enumerate([target]+chosen):
                rec=get_record(i)
                row=dict(star=r.star,date=label,field=j,scan=i,source=snap.name.loc[i],mjd=snap.mjd.loc[i],
                         reference_time=snap.mjd.loc[target],reference_hz=start,rate=rate)
                if rec is not None:row.update(rec)
                out.append(row)
                print(now(),label,r.star,j,i,row['source'],bool(rec),flush=True)
    table=pd.DataFrame(out)
    assert len(table)==48
    table.to_csv(ROOT/'archive.csv',index=False,float_format='%.16g')

def native(r,download=False):
    rec=dict(url=r.url,md5=r.md5,bytes=int(r.bytes))
    limit=117_000_000 if download else 0
    args=dict(channels=131072,cache=REMOTE,limit=limit)
    try:
        f,p,h=remote_h5.cutout(rec,r.reference_hz*1.e-6,rows=range(16),**args)
    except ValueError as exc:
        if 'integration' not in str(exc):raise
        _,_,h=remote_h5.cutout(rec,r.reference_hz*1.e-6,rows=[0],**args)
        if h['nt']<12:raise
        f,p,h=remote_h5.cutout(rec,r.reference_hz*1.e-6,rows=range(h['nt']),**args)
    assert h['source_name'].strip().upper()==r.source.upper()
    assert abs(h['tstart']-r.mjd)*86400<1.1
    # GBT fine products changed cadence in 2016. Respect each native grid.
    assert any(abs(-h['foff']*1.e6-width)<.00001 and abs(h['tsamp']-duration)<.00001
               for width,duration in [(2.83550341845,17.986224128),(2.79396772385,18.253611008)])
    assert np.isfinite(p).all()
    return f*1.e6,p,h

def collect():
    records=pd.read_csv(ROOT/'archive.csv')
    rows=[]
    for r in records.itertuples():
        name=f'{r.star}_{r.date}_{r.field}'
        path=SCR/(name+'.npz')
        checkpoint=SCR/(name+'.meta')
        if path.exists() and checkpoint.exists():
            rows.append(json.loads(checkpoint.read_text()))
            continue
        if pd.isna(r.url):
            print('not indexed',name)
            continue
        try:
            f,p,h=native(r,True)
            np.savez_compressed(path,f=f,p=p,tsamp=h['tsamp'],tstart=h['tstart'])
            row=dict(star=r.star,date=r.date,field=r.field,scan=r.scan,source=r.source,
                     tstart=h['tstart'],tsamp=h['tsamp'],integrations=len(p),min_hz=f[0],max_hz=f[-1],
                     sha256=hashlib.sha256(p.astype('<f4',copy=False).tobytes()).hexdigest())
            checkpoint.write_text(json.dumps(row))
            rows.append(row)
            print(now(),name,len(rows),h['downloaded_bytes'],flush=True)
            time.sleep(2.)
        except Exception:
            print(now(),'failed',name,flush=True)
            traceback.print_exc()
            time.sleep(4.)
    pd.DataFrame(rows).to_csv(ROOT/'blocks.csv',index=False,float_format='%.16g')
    print(now(),'processed',len(rows),flush=True)
if __name__=='__main__':
    if not (ROOT/'archive.csv').exists() or '--index' in sys.argv: bind()
    if '--index' not in sys.argv: collect()
