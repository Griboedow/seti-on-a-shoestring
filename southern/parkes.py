"""Read the public Parkes 10 cm spectral image headers for HIP 113368."""
from pathlib import Path
import numpy as np,pandas as pd
import requests,sys,re,time,hashlib,json
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'offcheck'))
from remote_h5 import Remote,h5py

class Parkes(Remote):
    """The original Parkes data service has different URLs from the GBT archive."""
    def __init__(self,row,limit=1_000_000):
        self.url=row['url']
        if not re.fullmatch(r'http://blpd8\.ssl\.berkeley\.edu/dl/Parkes_[0-9]{5}_[0-9]+_HIP113368_[SR]_fine\.h5',self.url):
            raise ValueError('Expected an indexed Parkes 10 cm file for this system')
        self.size=int(row['size'])
        self.pos=self.total=0
        self.limit=limit
        self.folder=SCR/'ranges'/hashlib.sha256((self.url+' '+row['md5sum']).encode()).hexdigest()[:20]
        self.folder.mkdir(parents=True,exist_ok=True)
        self.client=requests.Session()
        self.client.max_redirects=0
        self.buf={}

def catalog():
    p=ROOT/'archive.csv'
    if p.exists():return pd.read_csv(p)
    u='https://seti.berkeley.edu/opendata/api/query-files'
    r=requests.get(u,params={'target':'HIP113368','grades':'fine'},timeout=90)
    r.raise_for_status()
    q=pd.DataFrame(r.json()['data'])
    q=q[(q.telescope=='Parkes')&(q.file_type=='HDF5')&q.target.isin(['HIP113368_S','HIP113368_R'])]
    q=q.sort_values('mjd').reset_index(drop=True)
    assert q.url.is_unique and q.mjd.is_unique
    q['key']=['p%02d'%i for i in range(len(q))]
    q=q[['key','id','target','mjd','ra','decl','center_freq','size','md5sum','url']]
    q.to_csv(p,index=False)
    return q

def metadata(row):
    with Parkes(row) as r:
        with h5py.File(r,'r') as hd:
            assert isinstance(hd.get('data',getlink=True),h5py.HardLink)
            a=hd['data']
            if '--one' in sys.argv:
                print(a.shape,a.chunks,a.dtype,a.compression,flush=True)
                print({k:str(v)[:70] for k,v in a.attrs.items()},flush=True)
            out=dict(key=row['key'],nt=a.shape[0],channels=a.shape[-1],
                     time_chunk=a.chunks[0],channel_chunk=a.chunks[-1])
            for k in ['source_name','fch1','foff','tsamp','tstart','src_raj','src_dej','telescope_id','nchans']:
                b=a.attrs[k]
                if isinstance(b,np.ndarray):b=b.item()
                if isinstance(b,bytes):b=b.decode('ascii')
                if isinstance(b,np.generic):b=b.item()
                out[k]=b
            assert a.ndim==3 and a.shape[1]==1 and a.dtype==np.dtype('<f4')
            assert a.shape[-1]==out['nchans']
            return out
def headers():
    q=catalog()
    if '--one' in sys.argv:q=q.head(1)
    records=[]
    for row in q.to_dict('records'):
        p=SCR/(row['key']+'_header.json')
        if not p.exists():
            h=metadata(row)
            p.write_text(json.dumps(h))
            print(row['key'],h['source_name'],h['nt'],h['tsamp'],h['fch1'],h['foff'],flush=True)
            time.sleep(2.)
        records.append(json.loads(p.read_text()))
    if '--one' not in sys.argv:pd.DataFrame(records).to_csv(ROOT/'headers.csv',index=False)
if __name__=='__main__':headers()
