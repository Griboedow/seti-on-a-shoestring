"""Read the P1009 metadata and selected time ranges without downloading whole files."""
import hashlib
import io
import json
from pathlib import Path
import time
import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
ROOT = "https://data.csiro.au/dap/ws/v2/collections/39725/downloadfile?fileName=raw/"
FILES = {"cal":("uwl_190408_055409_0.sf",12243663360,8192,112,64,21249.),
         "obs":("uwl_190408_055757_0.sf",12221297280,32768,28,16,21477.000886)}
TABLE, META, STRIP = 25920,266280,13312
CHANNELS = np.arange(1568,1632)
FREQ = 704.5+CHANNELS
SHIFT = np.rint(4.148808e9*67.97*(FREQ**-2-2304.**-2)/16).astype(int)
PERIOD = 89405.7/16
GROUPS = {"train":range(5,21),"A":range(48,80),"B":range(112,144)}
URLS = {}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def record(name,d,create=False):
    p = HERE/name
    if create and not p.exists():
        p.write_bytes((json.dumps(d,indent=2,allow_nan=False)+"\n").encode())
    assert json.loads(p.read_bytes())==d,name


def pin(name,files,create=False):
    values = {}
    for key in files:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        values[key] = sha(b)
    record(name,values,create)


def compare(name,d,create=False):
    path = HERE/name
    if create and not path.exists():
        np.savez_compressed(path,**d)
    with np.load(path,allow_pickle=False) as a:
        assert set(d)==set(a.files)
        for k,x in d.items():
            np.testing.assert_allclose(x,a[k],rtol=3e-7,atol=2e-8,err_msg=k)


def request(key,a,n):
    import requests
    name,size = FILES[key][:2]
    base = ROOT+name
    header = {"Range":f"bytes={a}-{a+n-1}","Accept-Encoding":"identity"}
    for i in range(5):
        time.sleep(1.05*2**i)
        try:
            t = time.monotonic()
            with requests.get(URLS.get(key,base),stream=True,headers=header,timeout=(20,90)) as r:
                if r.status_code!=206 or r.headers.get("Content-Range")!=f"bytes {a}-{a+n-1}/{size}":
                    raise IOError(f"Bad range response {r.status_code}")
                b = bytearray()
                for part in r.iter_content(2**20):
                    b.extend(part)
                    time.sleep(max(0,t+len(b)/(24*2**20)-time.monotonic()))
                if len(b)!=n:
                    raise IOError("Truncated interval")
                URLS[key] = r.url
                return b
        except (OSError,requests.RequestException):
            URLS.pop(key,None)
            if i==4:
                raise RuntimeError(f"Transfer failed at {key} {a}:{a+n}") from None


def header(key,b):
    from astropy.io import fits
    import warnings
    _,_,block,nrow,step,start = FILES[key]
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="File may have been truncated")
        with fits.open(io.BytesIO(b)) as f:
            a = f[0].header
            h = f["SUBINT"].header
            assert a["PROJID"]=="P1009" and a["SRC_NAME"]==("J0835-4510_R" if key=="cal" else "J0835-4510")
            assert a["STT_IMJD"]==58581 and abs(a["STT_SMJD"]+a["STT_OFFS"]-start)<1e-8
            assert a["FD_POLN"]=="LIN" and a["FD_HAND"]==-1 and a["BE_PHASE"]==1
            if key=="cal":
                assert a["CAL_MODE"]=="SYNC" and a["CAL_FREQ"]==11.123 and a["CAL_DCYC"]==.5
            else:
                assert a["CAL_MODE"]=="OFF" and a["CHAN_DM"]==67.97
            assert h["NSUBOFFS"]==0 and f["SUBINT"].fileinfo()["datLoc"]==TABLE
            assert (h["NAXIS1"],h["NAXIS2"])==(META+block*STRIP,nrow)
            assert h["TDIM10"]==f"(3328,4,{block})"
            assert h["NBITS"]==8 and h["SIGNINT"]==0 and h["ZERO_OFF"]==127.5
            assert h["POL_TYPE"]=="AABBCRCI" and abs(h["TBIN"]*1e6-step)<1e-10
            assert list(f["SUBINT"].columns.names[5:])==["DAT_FREQ","DAT_WTS","DAT_OFFS","DAT_SCL","DATA"]


class Reader:
    def __init__(self,key,online):
        self.key = key
        self.online = online
        self.manifest = []
        self.rows = {}
        self.block = FILES[key][2]
        header(key,self.fetch(0,TABLE))

    def fetch(self,a,n):
        assert 0<=a<a+n<=FILES[self.key][1]
        chunks = []
        while n:
            size = min(n,32*2**20)
            p = SCR/f"{self.key}_{a}_{size}.bin"
            if not p.exists():
                if not self.online:
                    raise FileNotFoundError(p)
                SCR.mkdir(exist_ok=True)
                p.write_bytes(request(self.key,a,size))
            b = p.read_bytes()
            assert len(b)==size
            self.manifest.append(dict(file=self.key,start=int(a),length=int(size),sha256=sha(b)))
            chunks.append(b)
            a,n = a+size,n-size
        return b"".join(chunks)

    def metadata(self,row):
        if row not in self.rows:
            pos = TABLE+row*(self.block*STRIP+META)
            b = self.fetch(pos,META)
            i,dt,t,_,_ = np.frombuffer(b,">f8",count=5)
            assert abs(dt-.524288)<1e-9 and abs(t-(row+.5)*dt)<1e-8
            f = np.frombuffer(b,">f8",count=STRIP,offset=40)
            assert np.array_equal(f[:3328],np.arange(3328)+704.5)
            w,off,scl = np.frombuffer(b,">f4",offset=40+8*STRIP).reshape(3,STRIP)
            off,scl = [v.reshape(4,3328)[:,CHANNELS].astype(float) for v in (off,scl)]
            valid = (w[CHANNELS]>0)&np.isfinite(w[CHANNELS])
            valid &= (np.isfinite(off)&np.isfinite(scl)&(scl!=0)).all(axis=0)
            self.rows[row] = (valid,off,scl)
        return self.rows[row]

    def read(self,first,n,products=4):
        assert 0<=first<first+n<=FILES[self.key][3]*self.block
        arrays,ends,ok = [],[],np.ones(64,bool)
        while n:
            row,j = divmod(int(first),self.block)
            valid,off,scl = self.metadata(row)
            ok &= valid
            count = min(n,self.block-j)
            a = TABLE+row*(self.block*STRIP+META)+META+j*STRIP
            raw = self.fetch(a,count*STRIP)
            x = np.frombuffer(raw,np.uint8).reshape(count,4,3328)[:,:products,1568:1632]
            arrays.append((x.astype(float)-127.5)*scl[:products]+off[:products])
            ends.append((x==0)|(x==255))
            first,n = first+count,n-count
        return np.concatenate(arrays),np.concatenate(ends),ok

    def close(self,name):
        entry = dict(file=FILES[self.key][0],url=ROOT+FILES[self.key][0],
                     bytes=FILES[self.key][1],pieces=self.manifest)
        record(name+"_ranges.json",entry,self.online)
