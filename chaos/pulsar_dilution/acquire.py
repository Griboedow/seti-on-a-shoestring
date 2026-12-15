"""Read disjoint P1009 rotation windows without touching the parent cache."""
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
OLD = HERE.parent/"pulsar_swing"
sys.path.insert(0,str(OLD))
import archive
from reduce import pulse

PLAN = ["intake.md","acquire.py"]+["../pulsar_swing/"+s for s in (
    "archive.py","reduce.py","profiles.npz","reference.npz","pilot.json","pilot_lock.json",
    "observation_ranges.json","timing_ranges.json","protocol.md","measurements.json")]
NAMES = np.r_[80:112,144:164]
FILE,SIZE,BLOCK,ROWS,_,_ = archive.FILES["obs"]
TABLE,META,STRIP = archive.TABLE,archive.META,archive.STRIP
URL = archive.ROOT+FILE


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


def spans():
    phase = json.loads((OLD/"pilot.json").read_bytes())["timing"]["phase"]
    first = int(archive.SHIFT.min())
    count = 1024+int(np.ptp(archive.SHIFT))
    for j in NAMES.tolist():
        center = phase+round(j*archive.PERIOD)
        start = center-800+first
        assert 0<start<start+count<BLOCK*ROWS
        yield j,center,start,count


def previous():
    old = {}
    for role in ("timing","observation"):
        rows = json.loads((OLD/(role+"_ranges.json")).read_bytes())
        assert rows["bytes"]==SIZE and rows["url"]==URL
        for item in rows["pieces"]:
            key = item["start"],item["length"]
            if key in old:
                assert old[key]==item["sha256"]
            old[key] = item["sha256"]
    return old


def manifest():
    keys = [(0,TABLE,"header")]
    seen = set()
    for n,center,s,m in spans():
        while m:
            row,j = divmod(s,BLOCK)
            pos = TABLE+row*(META+STRIP*BLOCK)
            if row not in seen:
                keys.append((pos,META,"metadata"))
                seen.add(row)
            k = min(m,BLOCK-j)
            keys.append((pos+META+j*STRIP,k*STRIP,str(n)))
            s,m = s+k,m-k
    old = previous()
    assert len({(a,n) for a,n,_ in keys})==len(keys)
    for a,n,kind in keys:
        assert 0<=a<a+n<=SIZE
        for b,k in old:
            if a<b+k and b<a+n:
                assert kind in ("header","metadata") and (b,k)==(a,n)
    spans_new = sorted((a,a+n) for a,n,_ in keys)
    assert all(v<=w for (_,v),(w,_) in zip(spans_new,spans_new[1:]))
    return keys


class Source(archive.Reader):
    def __init__(self,online=False):
        self.old = previous()
        if online:
            import requests
            self.session = requests.Session()
            self.url = URL
        super().__init__("obs",online)

    def download(self,a,n):
        import requests
        hdr = {"Range":f"bytes={a}-{a+n-1}","Accept-Encoding":"identity"}
        for i in range(5):
            time.sleep(.85*2**i)
            t = time.monotonic()
            try:
                with self.session.get(self.url,headers=hdr,timeout=(15,80),stream=True) as r:
                    if r.status_code!=206 or r.headers.get("Content-Range")!=f"bytes {a}-{a+n-1}/{SIZE}":
                        raise IOError("Expected exact range")
                    b = bytearray()
                    for block in r.iter_content(2**20):
                        b.extend(block)
                        time.sleep(max(0,t+len(b)/(24*2**20)-time.monotonic()))
                    if len(b)!=n:
                        raise IOError("Truncated interval")
                    self.url = r.url
                    return b
            except (OSError,requests.RequestException):
                self.url = URL
                if i==4:
                    raise RuntimeError(f"Transfer failed at offset {a}") from None

    def fetch(self,a,n):
        name = f"obs_{a}_{n}.bin"
        path = SCR/name
        if not path.exists() and (a,n) in self.old and (OLD/"scratch"/name).exists():
            path = OLD/"scratch"/name
        if not path.exists():
            if not self.online:
                raise FileNotFoundError(path)
            SCR.mkdir(exist_ok=True)
            path.write_bytes(self.download(a,n))
        b = path.read_bytes()
        h = sha(b)
        assert len(b)==n
        if (a,n) in self.old:
            assert h==self.old[a,n]
        self.manifest.append(dict(start=a,length=n,sha256=h))
        return b

    def finish(self):
        if self.online:
            self.session.close()
        for (a,n,_),item in zip(manifest(),self.manifest,strict=True):
            assert (item["start"],item["length"])==(a,n)
        record("ranges.json",dict(url=URL,bytes=SIZE,pieces=self.manifest),self.online)


def collect():
    pin("intake.json",PLAN,True)
    items = manifest()
    source = Source(True)
    for a,n,kind in items[1:]:
        source.fetch(a,n)
        print(kind,a,n,flush=True)
    source.finish()


def reduce():
    reader = Source()
    with np.load(OLD/"reference.npz") as f:
        ref = dict(f)
    rows = []
    for _,_,start,count in spans():
        rows.append(pulse(*reader.read(start,count),ref))
    reader.finish()
    d = {k:np.stack([r[k] for r in rows]) for k in ("x","intensity","off","endpoints","channels")}
    d["rotation"] = NAMES
    d["center"] = np.array([s[1] for s in spans()])
    return d


if __name__=="__main__":
    collect()
