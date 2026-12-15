"""Cache and verify explicit PSRFITS intensity-pilot and later event intervals."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import numpy as np
import p981 as p

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"/"ranges"
FIRST = [(0,x,12000) for x in range(20000,116000,12000)]


def manifest(name,windows,offline=False):
    SCR.mkdir(parents=True,exist_ok=True)
    spec = sorted(set((i,row,base,count) for i,first,n in windows
                for row,s,t,base,count in p.spans(i,first,n)))
    def job(j):
        i,row,base,count = j
        f = SCR/f"{i}_{base}_{count}.bin"
        if not f.exists() and not offline:
            f.write_bytes(p.get(i,base,count))
        raw = f.read_bytes()
        assert len(raw)==count
        return dict(file=i,row=row,start=base,count=count,sha256=hashlib.sha256(raw).hexdigest())
    with ThreadPoolExecutor(max_workers=2) as pool:
        out = []
        for j,r in enumerate(pool.map(job,spec)):
            out.append(r)
            if (j+1)%5==0:
                print(j+1,len(spec),flush=True)
    for i,r in sorted({(x[0],x[1]) for x in spec}):
        f = p.ROOT/(p.name(i)+(".meta" if not r else f".row{r:02d}"))
        if offline:
            assert f.exists()
        p.rowmeta(i,r)
        out.append(dict(file=i,row=r,start=0 if not r else p.TABLE+r*p.STRIDE,
                        count=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
    loc = HERE/(name+".json")
    if not loc.exists() and not offline:
        loc.write_bytes((json.dumps(out,indent=2)+"\n").encode())
    assert out==json.loads(loc.read_text())
    return out


def get(i,start,n,ch):
    for row,idx,count,base,size in p.spans(i,start,n):
        info,freq,w,offs,scl = p.rowmeta(i,row)
        good = (w>0)&np.all(np.isfinite(scl)&(scl!=0)&np.isfinite(offs),axis=0)
        raw = np.fromfile(SCR/f"{i}_{base}_{size}.bin",dtype=np.uint8).reshape(count,4,p.NCHAN)
        yield raw[:,:,ch],freq[ch],offs[:,ch],scl[:,ch],good[ch]


if __name__=="__main__":
    print(len(manifest("pilot_ranges",FIRST)))
