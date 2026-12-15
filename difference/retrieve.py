"""Two disjoint sets of WISE scan fluxes. The fourth band needs a saved forecast."""
from targets import ROOT, SCR, np, pd, sys, json, hashlib, save
from concurrent.futures import ThreadPoolExecutor
from threading import local
import time, requests, io, gzip

IRSA = 'https://irsa.ipac.caltech.edu/TAP/sync'
CLIENT = local()
DTYPE = dict(scan_id=str, cc_flags=str, moon_masked=str)
BASE = 'ra dec mjd scan_id frame_num qual_frame cc_flags moon_masked sso_flg'.split()
ATTR = 'flux sigflux mpro sigmpro sat rchi2 x y'.split()
LOCK = ['protocol.md','methods.md','spectra.csv','targets.csv.gz','rank.py','reduce.py',
        'predictions.csv','controls.csv','forecasts.csv','early_files.csv']

def sha(name):
    b = (ROOT/name).read_bytes()
    if name.endswith('.gz'):
        return hashlib.sha256(b).hexdigest()
    return hashlib.sha256(b.replace(b'\r\n',b'\n')).hexdigest()

def verify(create=False):
    p = ROOT/'lock.json'
    if create:
        with p.open('x',newline='\n') as f:
            json.dump({k:sha(k) for k in LOCK},f,indent=2)
            f.write('\n')
    assert json.loads(p.read_bytes()) == {k:sha(k) for k in LOCK}

def positions(late):
    t = pd.read_csv(ROOT/'targets.csv.gz')
    if late:
        verify()
        ids = set(pd.read_csv(ROOT/'predictions.csv').source_id) | set(pd.read_csv(ROOT/'controls.csv').source_id)
        t = t[t.source_id.isin(ids)].copy()
        assert len(t) == len(ids)
    t['ra_in'] = (t.RA_ICRS - 5.65*t.pmRA/3.6e6/np.cos(np.radians(t.DE_ICRS))) % 360.
    t['dec_in'] = t.DE_ICRS - 5.65*t.pmDE/3.6e6
    return t.reset_index(drop=True)

def batch(side, d, idx):
    if not hasattr(CLIENT,'session'):
        CLIENT.session = requests.Session()
        CLIENT.session.headers.update({'User-Agent':'variable infrared light / SETI on a Shoestring'})
    p = SCR/f'{side}{idx}.csv.gz'
    info = p.with_suffix('.json')
    coord = d[['ra_in','dec_in']].copy()
    coord.insert(0,'idx_in',np.arange(1,len(d)+1))
    data = coord.to_csv(index=False,float_format='%.9f',lineterminator='\n').encode()
    bands = (2,3) if side == 'early' else (4,)
    cols = BASE + [f'w{j}{k}' for j in bands for k in ATTR]
    q = (f"SELECT {','.join(cols)},TAP_UPLOAD.pos.idx_in FROM allsky_4band_p1bs_psd WHERE "
         "CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.00111111111))=1")
    key = hashlib.sha256(q.encode()+data).hexdigest()
    if p.exists() and info.exists():
        r = json.loads(info.read_bytes())
        assert key == r['query'] and r['sha256'] == hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()
        return [r]
    split = p.with_suffix('.split')
    if not split.exists():
        for attempt in range(5):
            try:
                time.sleep(2+12*attempt)
                r = CLIENT.session.post(IRSA,data=dict(QUERY=q,FORMAT='csv',LANG='ADQL',REQUEST='doQuery',
                   UPLOAD='pos,param:table',MAXREC='100000'),files={'table':('positions.csv',data,'text/csv')},
                   timeout=(25,180))
                if r.status_code == 400:
                    raise ValueError(r.text[:350])
                r.raise_for_status()
                if not r.content.startswith(b'ra,'):
                    raise ValueError(r.content[:220])
                x = pd.read_csv(io.BytesIO(r.content),dtype=DTYPE)
                if len(x) >= 100000:
                    break
                assert list(x.columns) == cols+['idx_in']
                assert x.idx_in.between(1,len(d)).all()
                x['source_id'] = d.source_id.to_numpy()[x.idx_in.to_numpy(dtype=int)-1]
                x = x.drop(columns='idx_in').sort_values(['source_id','mjd','scan_id','frame_num','ra','dec'])
                body = x.to_csv(index=False,lineterminator='\n').encode()
                record = dict(file=p.name,query=key,stars=len(d),rows=len(x),sha256=hashlib.sha256(body).hexdigest())
                p.write_bytes(gzip.compress(body,compresslevel=3,mtime=0))
                info.write_text(json.dumps(record))
                print(time.strftime('%H:%M:%S',time.gmtime()),side,idx,len(d),len(x),flush=True)
                return [record]
            except requests.RequestException as e:
                print(idx,attempt,type(e).__name__,flush=True)
                if len(d) >= 30 and isinstance(e,requests.Timeout):
                    break
    if len(d) < 10:
        raise RuntimeError('Small batch failed '+idx)
    split.touch()
    m = len(d)//2
    return batch(side,d.iloc[:m],idx+'a')+batch(side,d.iloc[m:],idx+'b')

def fetch(late=False):
    d = positions(late)
    records = []
    side = 'late' if late else 'early'
    size = 120
    def task(i):
        return batch(side,d.iloc[i:i+size],f'{i//size:03d}')
    if '--one' in sys.argv:
        task(0)
        return
    with ThreadPoolExecutor(max_workers=2) as workers:
        for chunk in workers.map(task,range(0,len(d),size)):
            records.extend(chunk)
    q = ROOT/(side+'_files.csv')
    save(pd.DataFrame(records),q.with_suffix('.tmp'))
    q.with_suffix('.tmp').replace(q)
    print(side,len(d),'stars',sum(r['rows'] for r in records),'frames')

if __name__ == '__main__':
    fetch('--late' in sys.argv)
