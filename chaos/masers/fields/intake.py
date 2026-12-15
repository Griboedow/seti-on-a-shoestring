"""Source and offset GBT voltages covering the four OH lines."""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import time
import numpy as np
import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from voltage import BLOCKS,HEAD,N,SIZE,FILES,centre,sha,read,write

CACHE = HERE/"scratch"
FIELDS = {"W75S":(309.7546,42.4968,-3.2,21979,22305),"S269":(93.6644,13.8361,19.7,21051,21380)}
STAGES = {"A":0,"B":10,"OFF":0}
CHANS = {2:(-1,53),3:(-1,7,8,26)}


def select():
    name=HERE/"files.csv"
    if name.exists():
        return
    rows=[]
    for field in FIELDS:
        url="https://seti.berkeley.edu/opendata/api/query-files"
        src=requests.get(url,params={"target":field},timeout=30)
        src.raise_for_status()
        for stage,idx in STAGES.items():
            target="DIAG_"+field+("_OFF" if stage=="OFF" else "")
            for node in CHANS:
                r,=[r for r in src.json()["data"] if r["target"]==target and
                    f"/BLP{node:02}/" in r["url"] and r["url"].endswith(f".{idx:04}.raw")]
                assert r["size"]==SIZE and r["center_freq"]==centre(node,31.5)/1e6
                rows.append(dict(field=field,stage=stage,node=node,**{k:r[k] for k in
                                 ("target","id","md5sum","url","ra","decl","center_freq")}))
    write(name,rows)


def jobs(stage):
    return [(r,k,ch) for r in read(HERE/"files.csv") if r["stage"]==stage
            for k in BLOCKS for ch in CHANS[int(r["node"])]]


def path(r,k,ch):
    return CACHE/f"{r['id']}_{k}_{ch}.bin"


def offsets(k,ch):
    start=k*(HEAD+N*4*64)+(HEAD+ch*N*4 if ch>=0 else 0)
    return start,start+(N*4 if ch>=0 else HEAD)-1


def header(b,r,k):
    cards=[b[i:i+80].decode("ascii").strip() for i in range(0,6560,80)]
    assert cards[-1]=="END"
    d={s[:8].strip():s[10:].strip().strip("'").strip() for s in cards[:-1]}
    assert d["SRC_NAME"]==r["target"] and d["PKTFMT"]=="1SFA" and d["FD_POLN"]=="LIN"
    start=FIELDS[r["field"]][4 if r["stage"]=="OFF" else 3]
    for key,v in dict(OBSFREQ=float(r["center_freq"]),NPOL=4,NBITS=8,OBSNCHAN=64,
                      DIRECTIO=1,NDROP=0,BLOCSIZE=N*4*64,OVERLAP=0,CHAN_BW=-2.9296875,
                      PKTIDX=(k+128*STAGES[r["stage"]])*16384,STT_IMJD=58060,STT_SMJD=start).items():
        assert float(d[key])==v,(r["id"],k,key,d[key],v)
    return int(d["PKTIDX"])


def fetch(job):
    r,k,ch=job
    start,end=offsets(k,ch)
    p=path(r,k,ch)
    if not p.exists():
        for i in range(4):
            try:
                hdr={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"}
                with requests.get(r["url"],headers=hdr,stream=True,timeout=(8,25)) as res:
                    res.raise_for_status()
                    assert res.status_code==206 and res.headers["Content-Range"]==f"bytes {start}-{end}/{SIZE}"
                    b=res.content
                    assert len(b)==end-start+1
                p.write_bytes(b)
                break
            except requests.RequestException:
                if i==3:
                    raise
                time.sleep(i+1)
    b=p.read_bytes()
    assert len(b)==end-start+1
    return dict(id=r["id"],block=k,channel=ch,start=start,end=end,sha256=sha(b),
                pktidx=header(b,r,k) if ch<0 else "")


def load(stage):
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        rows=list(pool.map(fetch,jobs(stage)))
    dest=HERE/f"{stage}_ranges.csv"
    if dest.exists():
        assert [x["sha256"] for x in rows]==[x["sha256"] for x in read(dest)]
    else:
        write(dest,rows)


def samples(field,stage,node,ch):
    row,=[r for r in read(HERE/"files.csv") if r["field"]==field and r["stage"]==stage and int(r["node"])==node]
    x=np.stack([np.fromfile(path(row,k,ch),np.int8).reshape(N,2,2) for k in BLOCKS]).astype(np.float32)
    return x[...,0]+1j*x[...,1]


if __name__=="__main__":
    select()
    load("A")
