"""Paired early or held-out NEOWISE frames, requested in disjoint date ranges."""
from targets import np,pd,ROOT,SCR,SESSION,save,io,json,hashlib,time,sys
import gzip,requests
from concurrent.futures import ThreadPoolExecutor
from threading import local
CLIENT=local()

def client():
    if not hasattr(CLIENT,'session'):
        CLIENT.session=requests.Session()
        CLIENT.session.headers.update(SESSION.headers)
    return CLIENT.session
IRSA='https://irsa.ipac.caltech.edu/TAP/sync'
SPLIT=58484
COLS=['ra','dec','mjd','scan_id','frame_num','cc_flags','moon_masked','qual_frame','qi_fact','sso_flg','nb']
ATTR=['mpro','sigmpro','flux','sigflux','sat','rchi2']
COLS.extend(f'w{j}{k}' for j in [1,2] for k in ATTR)
DTYPE={k:str for k in ['scan_id','cc_flags','moon_masked']}
def digest(f):
    return hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()

def verify():
    m=json.loads((ROOT/'lock.json').read_text())
    for name,value in m.items():assert digest(ROOT/name)==value,name

def positions(late):
    d=pd.read_csv(ROOT/'targets.csv',dtype={'source_id':'int64'})
    if late:
        verify()
        ids=set(pd.read_csv(ROOT/'nominations.csv').source_id)|set(pd.read_csv(ROOT/'controls.csv').source_id)
        d=d[d.source_id.isin(ids)].copy()
        assert len(d)==len(ids)
    year=2021.7 if late else 2016.5
    dt=year-d.ref_epoch
    d['ra_in']=(d.ra+d.pmra*dt/3.6e6/np.cos(np.radians(d.dec)))%360.
    d['dec_in']=d.dec+d.pmdec*dt/3.6e6
    return d.reset_index(drop=True)

def cache(side,idx):
    return SCR/f'{side}{idx}.csv.gz'

def batch(side,d,idx):
    p=cache(side,idx)
    dates='mjd<58484' if side=='early' else 'mjd>=58484'
    coord=d[['ra_in','dec_in']].copy()
    coord.insert(0,'idx_in',np.arange(1,len(d)+1))
    data=coord.to_csv(index=False,float_format='%.9f',lineterminator='\n').encode()
    q=(f"SELECT {','.join(COLS)},TAP_UPLOAD.pos.idx_in FROM neowiser_p1bs_psd WHERE "
       "CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.00111111111))=1"
       f" AND {dates}")
    key=hashlib.sha256(q.encode()+data).hexdigest()
    info=p.with_suffix('.json')
    if p.exists() and info.exists():
        r=json.loads(info.read_text())
        assert key==r['query'] and r['sha256']==hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()
        return [r]
    split=p.with_suffix('.split')
    if not split.exists():
        for attempt in range(5):
            try:
                time.sleep(2+12*attempt)
                r=client().post(IRSA,data=dict(QUERY=q,FORMAT='csv',LANG='ADQL',REQUEST='doQuery',
                   UPLOAD='pos,param:table',MAXREC='100000'),files={'table':('positions.csv',data,'text/csv')},
                   timeout=(25,240))
                if r.status_code==400:raise ValueError(r.text[:350])
                r.raise_for_status()
                if not r.content.startswith(b'ra,'):raise ValueError(r.content[:220])
                x=pd.read_csv(io.BytesIO(r.content),dtype=DTYPE)
                if len(x)>=100000:break
                assert list(x.columns)==COLS+['idx_in']
                assert x.idx_in.between(1,len(d)).all()
                assert ((x.mjd>=SPLIT)==(side=='late')).all()
                x['source_id']=d.source_id.to_numpy()[x.idx_in.to_numpy(dtype=int)-1]
                x=x.drop(columns='idx_in').sort_values(['source_id','mjd','scan_id','frame_num','ra','dec'])
                body=x.to_csv(index=False,lineterminator='\n').encode()
                record=dict(file=p.name,query=key,stars=len(d),rows=len(x),sha256=hashlib.sha256(body).hexdigest())
                p.write_bytes(gzip.compress(body,compresslevel=3,mtime=0))
                info.write_text(json.dumps(record))
                print(time.strftime('%H:%M:%S',time.gmtime()),side,idx,len(d),len(x),flush=True)
                return [record]
            except requests.RequestException as e:
                print(idx,attempt,type(e).__name__,flush=True)
                if len(d)>=16 and isinstance(e,requests.Timeout):break
    if len(d)<10:raise RuntimeError('Small batch failed '+idx)
    split.touch()
    m=len(d)//2
    return batch(side,d.iloc[:m],idx+'a')+batch(side,d.iloc[m:],idx+'b')

def fetch(late=False):
    d=positions(late)
    records=[]
    side='late' if late else 'early'
    size=20
    def task(i):
        return batch(side,d.iloc[i:i+size],f'{i//size:03d}')
    if '--one' in sys.argv:
        task(0)
        return
    with ThreadPoolExecutor(max_workers=2) as workers:
        for chunk in workers.map(task,range(0,len(d),size)):
            records.extend(chunk)
    q=ROOT/(side+'_files.csv')
    save(pd.DataFrame(records),q.with_suffix('.tmp'))
    q.with_suffix('.tmp').replace(q)
    print(side,len(d),'stars',sum(r['rows'] for r in records),'frames')
if __name__=='__main__':fetch('--late' in sys.argv)
