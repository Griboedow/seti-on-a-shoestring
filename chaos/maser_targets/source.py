"""Fetch only the six named records and bounded blocks. No automatic holdout reads."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv
import hashlib
import json
import time
import numpy as np
import requests

HERE=Path(__file__).resolve().parent
CACHE=HERE/"scratch"
INDEX="https://seti.berkeley.edu/opendata/api/query-files"
FS=2929687.5
STEPS=256
FFT=16384
SETS={"early":range(2,6),"check":range(6,10)}
TARGETS={7129:("W3",3,79763),4071:("W3",2,79763),7093:("HIP9480",3,80118),
         4035:("HIP9480",2,80118),115346:("DIAG_PSR_J1901+0435",4,82148),
         115330:("DIAG_PSR_J1903+0327",4,81738)}
FIELDS={"OH":("W3","HIP9480"),"methanol":("DIAG_PSR_J1901+0435","DIAG_PSR_J1903+0327")}
CHANNELS={2:(52,53),3:(6,7,8,25,26),4:(28,)}
LEVELS=np.array([3.335875,1.,-1.,-3.335875],dtype=np.float32)


def write(name,rows):
    with (HERE/name).open("w",encoding="utf-8",newline="") as out:
        w=csv.DictWriter(out,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(name):
    with (HERE/name).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def metadata():
    rows=[]
    for name in ("LOH","m67"):
        for r in json.loads((CACHE/(name+".json")).read_bytes())["data"]:
            if r["id"] not in TARGETS:
                continue
            target,node,start=TARGETS[r["id"]]
            assert target==r["target"].strip().upper() and r["url"].endswith(".0000.raw")
            assert abs((r["mjd"]%1)*86400-start)<1.1
            old=node!=4
            head=6400 if old else 6656
            block=33062912 if old else 134217728
            assert (head+block)*128==r["size"]
            rows.append(dict(target=target,node=node,seconds=start,id=r["id"],mjd=int(r["mjd"]),
                             ra=r["ra"],dec=r["decl"],freq=r["center_freq"],size=r["size"],
                             head=head,block=block,md5=r["md5sum"],url=r["url"]))
    assert len(rows)==len(TARGETS)
    write("files.csv",sorted(rows,key=lambda x:x["id"]))


def jobs(stage):
    for r in read("files.csv"):
        for k in SETS[stage]:
            for c in (-1,*CHANNELS[int(r["node"])]):
                yield r,k,c


def path(r,k,c):
    return CACHE/f"{r['id']}_{k}_{c}.bin"


def offsets(r,k,c):
    h,b=int(r["head"]),int(r["block"])
    p=(h+b)*k+(h+c*(b//64) if c>=0 else 0)
    return p,p+(h if c<0 else b//64)-1


def header(r,k,data):
    cards=[data[i:i+80].decode("ascii").strip() for i in range(0,6400,80)]
    assert cards[-1]=="END"
    d={s[:8].strip():s[10:].strip().strip("'").strip() for s in cards[:-1]}
    assert d["SRC_NAME"].upper()==r["target"] and d["PKTFMT"]=="1SFA" and d["FD_POLN"]=="LIN"
    two=int(r["node"])!=4
    for name,v in dict(OBSFREQ=float(r["freq"]),BLOCSIZE=int(r["block"]),DIRECTIO=int(not two),
                       NBITS=2 if two else 8,NPOL=4,OBSNCHAN=64,CHAN_BW=FS/1.e6,
                       STT_IMJD=int(r["mjd"]),STT_SMJD=int(r["seconds"]),NDROP=0,OVERLAP=0,
                       PKTIDX=k*(16144 if two else 16384)).items():
        assert float(d[name])==v,(r["id"],k,name,d[name],v)
    return int(d["PKTIDX"])


def fetch(job):
    r,k,c=job
    assert 2<=k<=9
    start,end=offsets(r,k,c)
    p=path(r,k,c)
    if not p.exists():
        for i in range(4):
            try:
                hdr={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"}
                with requests.get(r["url"],headers=hdr,stream=True,timeout=(10,25)) as res:
                    res.raise_for_status()
                    assert res.status_code==206 and res.headers["Content-Range"]==f"bytes {start}-{end}/{r['size']}"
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
    return dict(id=r["id"],block=k,channel=c,start=start,end=end,sha256=sha(b),
                pktidx=header(r,k,b) if c<0 else "")


def selection(create=False):
    p=HERE/"selection_lock.json"
    hashes={n:sha((HERE/n).read_bytes().replace(b"\r\n",b"\n")) for n in ("plan.md","files.csv","source.py")}
    if create and not p.exists():
        p.write_bytes((json.dumps(hashes,indent=2)+"\n").encode())
    assert hashes==json.loads(p.read_text())


def load(stage):
    selection()
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        rows=list(pool.map(fetch,jobs(stage)))
    dest=stage+"_ranges.csv"
    if (HERE/dest).exists():
        assert rows==[{k:int(v) if k in ("block","channel","start","end","pktidx") and v else v
                      for k,v in x.items()} for x in read(dest)]
    else:
        write(dest,rows)


def decode(b,two):
    if two:
        codes=np.frombuffer(b,dtype=np.uint8)
        x=LEVELS[(codes[:,None]>>np.array([0,2,4,6],dtype=np.uint8))&3]
    else:
        x=np.frombuffer(b,dtype=np.int8).reshape(-1,4).astype(np.float32)
    return x[:,0::2]+1j*x[:,1::2]


def voltage(stage,target,node,ch):
    r,=[r for r in read("files.csv") if r["target"]==target and int(r["node"])==node]
    return np.stack([decode(path(r,k,ch).read_bytes(),node!=4) for k in SETS[stage]])


if __name__=="__main__":
    if not (HERE/"files.csv").exists():
        metadata()
    selection(True)
    load("early")
