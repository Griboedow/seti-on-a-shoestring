"""Download two BL/MeerKAT archives and stream a compact numeric representation."""
from pathlib import Path
import gzip, json, hashlib, requests
import numpy as np
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
BASE='https://bldata.berkeley.edu/ATLAS/MeerKAT/'
keys='tstart frequency driftRate snr beam ra dec tsamp numTimesteps foff driftSteps'.split()
def reduce_archive(m):
    p=ROOT/f'atlas_hits_2025_{m}.json.gz'
    if not p.exists():
        with requests.get(BASE+p.name,stream=True,timeout=100) as r:
            r.raise_for_status()
            with p.with_suffix('.tmp').open('wb') as f:
                for chunk in r.iter_content(2**19):
                    f.write(chunk)
        p.with_suffix('.tmp').replace(p)
    digest=hashlib.sha256(p.read_bytes()).hexdigest()
    print(p.name,digest,flush=True)
    buf=b''; parts=[]; names={}; n=0
    with gzip.open(p,'rb') as f:
        while chunk:=f.read(2**22):
            buf+=chunk
            end=buf.rfind(b'},')
            if end<0: continue
            block,buf=buf[:end+1].lstrip(b'['),buf[end+2:]
            rows=json.loads(b'['+block+b']')
            tmp=np.array([[r[k] for k in keys] for r in rows])
            for r in rows:
                names[r['sourceName']]=names.get(r['sourceName'],0)+1
            parts.append(tmp)
            n+=len(rows)
    rows=json.loads(b'['+buf)
    parts.append(np.array([[r[k] for k in keys] for r in rows]))
    for r in rows: names[r['sourceName']]=names.get(r['sourceName'],0)+1
    a=np.vstack(parts)
    del parts
    print(m,a.shape,sorted(names.items(),key=lambda z:-z[1])[:10],flush=True)
    for i in [0,4,5,6,7,8,9]:
        u,c=np.unique(a[:,i],return_counts=True)
        print(m,keys[i],len(u),u[:10],c[:10],flush=True)
    np.savez(ROOT/f'hits{m}.npz',**{k:a[:,i] for i,k in enumerate(keys)})
    (ROOT/f'metadata{m}.json').write_text(json.dumps(dict(source=BASE+p.name,sha256=digest,rows=len(a),pointings=names),indent=2))
if __name__=='__main__':
    with ThreadPoolExecutor(2) as ex: list(ex.map(reduce_archive,['11','12']))

