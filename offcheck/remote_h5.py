"""Small random-access reads of public Green Bank HDF5 spectra over HTTPS.

The server must honour Range. Each decompressed chunk usually spans one time
integration by 1,048,576 channels and costs about 3 MB on the wire. The local
cache is indexed by the archive checksum and byte interval.
"""
import hashlib
import io
from pathlib import Path
import sys
from urllib.parse import urlparse
import numpy as np
import requests
import h5py

ROOT=Path(__file__).resolve().parent
DEFAULT_CACHE=ROOT/'scratch'/'ranges'
if (ROOT/'scratch'/'deps').is_dir():
    sys.path.insert(0,str(ROOT/'scratch'/'deps'))
import hdf5plugin

def index(hip,timeout=60):
    """Return all indexed fine-resolution files for a HIP target."""
    host='HIP'+str(int(str(hip).upper().removeprefix('HIP')))
    r=requests.get('https://seti.berkeley.edu/opendata/api/query-files',
                   params={'target':host},timeout=(12,timeout))
    r.raise_for_status()
    return [dict(url=x['url'],bytes=x['size'],md5=x['md5sum'],mjd=x['mjd'],source=x['target'])
            for x in r.json()['data'] if x['telescope']=='GBT' and x['target']==host
            and x['url'].endswith('gpuspec.0000.h5')]

class Remote(io.RawIOBase):
    def __init__(self,record,cache=DEFAULT_CACHE,limit=9_000_000):
        self.url=record['url']
        u=urlparse(self.url)
        if u.scheme!='https' or u.hostname!='bldata.berkeley.edu' or u.query or not u.path.endswith('.h5'):
            raise ValueError('Expected a public Berkeley HDF5 product URL')
        self.size=int(record['bytes'])
        self.pos=0
        self.total=0
        self.limit=limit
        k=hashlib.sha256((self.url+' '+str(record['md5'])).encode()).hexdigest()[:20]
        self.folder=Path(cache)/k
        self.folder.mkdir(parents=True,exist_ok=True)
        self.client=requests.Session()
        self.buf={}
    def readable(self):
        return True
    def seekable(self):
        return True
    def tell(self):
        return self.pos
    def seek(self,offset,whence=0):
        self.pos=[0,self.pos,self.size][whence]+int(offset)
        if self.pos<0:
            raise ValueError('Negative seek')
        return self.pos
    def close(self):
        self.client.close()
        super().close()
    def block(self,start,n):
        if (start,n) in self.buf:
            return self.buf[start,n]
        path=self.folder/f'{start}-{n}.dat'
        if path.exists():
            buf=path.read_bytes()
        else:
            if self.total+n>self.limit:
                raise ValueError('Read would exceed the per-open byte cap')
            end=start+n-1
            headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity'}
            for attempt in range(3):
                try:
                    with self.client.get(self.url,headers=headers,stream=True,timeout=(12,75)) as r:
                        if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {start}-{end}/{self.size}':
                            raise ValueError(f'Unexpected HTTP range response {r.status_code}')
                        buf=r.raw.read(n)
                        self.total+=len(buf)
                        if len(buf)!=n:
                            raise IOError('Incomplete range response')
                        path.write_bytes(buf)
                        break
                except (requests.RequestException,IOError):
                    if attempt==2:
                        raise
        if len(buf)!=n:
            raise IOError('Wrong cached range length')
        if n<=32768:
            self.buf[start,n]=buf
        return buf
    def read(self,n=-1):
        if n<0 or n>8_500_000:
            raise ValueError('Only bounded reads are permitted')
        n=min(n,max(0,self.size-self.pos))
        if not n:
            return b''
        start=self.pos
        if n<=8192:
            # HDF5 tree nodes are small. Coalesce nearby metadata accesses.
            lo=(start//16384)*16384
            stop=min(self.size,((start+n+16383)//16384)*16384)
            buf=self.block(lo,stop-lo)[start-lo:start-lo+n]
        else:
            buf=self.block(start,n)
        self.pos+=len(buf)
        return buf
    def readinto(self,b):
        data=self.read(len(b))
        b[:len(data)]=data
        return len(data)

def cutout(record,center_mhz,channels=4096,rows=(7,),cache=DEFAULT_CACHE,limit=9_000_000):
    """Return ascending MHz, power[time,frequency], metadata for selected rows.

    record is one dict from index(hip), or an archive_index.csv row as dict.
    center_mhz is rounded to a native channel. Output column channels//2 is
    the centre channel. Raise limit explicitly if multiple chunks are needed.
    """
    rows=[int(r) for r in rows]
    with Remote(record,cache=cache,limit=limit) as stream:
        with h5py.File(stream,'r') as f:
            if not isinstance(f.get('data',getlink=True),h5py.HardLink):
                raise ValueError('Expected an internal data array')
            d=f['data']
            if d.ndim!=3 or d.shape[1]!=1 or d.dtype!=np.dtype('<f4'):
                raise ValueError('Unexpected spectrum layout')
            if d.chunks and int(np.prod(d.chunks))*4>8_500_000:
                raise ValueError('Unexpectedly large data chunks')
            hdr={k:d.attrs[k] for k in ['source_name','fch1','foff','tsamp','tstart','nchans','src_raj','src_dej']}
            if isinstance(hdr['source_name'],bytes):
                hdr['source_name']=hdr['source_name'].decode('ascii')
            if hdr['foff']>=0 or d.shape[2]!=hdr['nchans']:
                raise ValueError('Expected a descending frequency grid')
            channel=round((center_mhz-hdr['fch1'])/hdr['foff'])
            high=channel+int(channels)//2+1
            low=high-int(channels)
            if low<0 or high>d.shape[2] or channels<1 or channels>1048576:
                raise ValueError('Cutout beyond dataset or width cap')
            if not rows or min(rows)<0 or max(rows)>=d.shape[0]:
                raise ValueError('Requested time row beyond dataset')
            grid=np.arange(high-1,low-1,-1)
            power=np.stack([d[i,0,low:high][::-1] for i in rows])
            hdr.update(first_native_index=high-1,nt=d.shape[0],downloaded_bytes=stream.total)
            return hdr['fch1']+grid*hdr['foff'],power,hdr
