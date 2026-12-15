"""Bounded BL range reads. These two recordings are 8-bit channel-major GUPPI."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from pathlib import Path
import time
import numpy as np
import requests

HERE = Path(__file__).resolve().parent
CACHE = HERE/"scratch"
ROOT = "http://blpd1.ssl.berkeley.edu/w3oh/AGBT17B_999_91/GUPPI"
FILES = {("A",2): (138301,"03850ebb3c9906fa8fa59a9cb0efdb48"),
         ("A",3): (138370,"f2844e419e2f847efb0eb2d8480affb2"),
         ("B",2): (138335,"bd0d4dbe1faf6847f9c87c88abd70f5f"),
         ("B",3): (138404,"83e83e4c2e85a92907f558bc04b5cd16")}
START = {"A":7044,"B":7702}
SCAN = {"A":59,"B":61}
BLOCKS = range(2,8)
N, HEAD, SIZE = 524288, 6656, 17180721152
FS = 2929687.5
BASE = 256
FFT = 16384
LINES = {"1612":(3,26,1612.23101),"1665":(3,7,1665.40184),
         "1667":(3,7,1667.35903),"1720":(2,53,1720.52998)}


def write(name, rows):
    with (HERE/name).open("w",encoding="utf-8",newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(name):
    with (HERE/name).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def centre(node, ch):
    return 2250e6 - (64*node+ch)*FS


def jobs(stage):
    return [(stage,node,k,ch) for node in (2,3) for k in BLOCKS
            for ch in ((-1,53) if node == 2 else (-1,7,26))]


def spec(stage,node,k,ch):
    fid,md5 = FILES[stage,node]
    url = (f"{ROOT}/BLP{node:02}/blc{node:02}_guppi_58110_{START[stage]:05}"
           f"_DIAG_W3OH_{SCAN[stage]:04}.0000.raw")
    start = k*(HEAD+N*4*64)+(HEAD+ch*N*4 if ch>=0 else 0)
    end = start+(N*4 if ch>=0 else HEAD)-1
    return dict(stage=stage,node=node,block=k,channel=ch,start=start,end=end,
                file_id=fid,file_md5=md5,url=url)


def path(stage,node,k,ch):
    return CACHE/f"{stage}_{node}_{k}_{ch}.bin"


def header(b,stage,node,k):
    cards = [b[i:i+80].decode("ascii").strip() for i in range(0,6560,80)]
    assert cards[-1] == "END"
    d = {s[:8].strip():s[10:].strip().strip("'").strip() for s in cards[:-1]}
    assert d["SRC_NAME"] == "DIAG_W3OH" and d["PKTFMT"] == "1SFA" and d["FD_POLN"] == "LIN"
    for key,v in dict(OBSFREQ=centre(node,31.5)/1e6,NPOL=4,NBITS=8,OBSNCHAN=64,
                      DIRECTIO=1,NDROP=0,BLOCSIZE=N*4*64,OVERLAP=0,CHAN_BW=-FS/1e6,
                      PKTIDX=k*16384,STT_IMJD=58110,STT_SMJD=START[stage]).items():
        assert float(d[key]) == v,(stage,node,k,key,d[key],v)
    return int(d["PKTIDX"])


def fetch(job):
    desc = spec(*job)
    start,end = desc["start"],desc["end"]
    p = path(*job)
    if not p.exists():
        for i in range(4):
            try:
                hdr = {"Range":f"bytes={start}-{end}", "Accept-Encoding":"identity"}
                with requests.get(desc["url"],headers=hdr,stream=True,timeout=(10,35)) as res:
                    res.raise_for_status()
                    assert res.status_code == 206 and res.headers["Content-Range"] == f"bytes {start}-{end}/{SIZE}"
                    b = res.content
                    assert len(b) == end-start+1
                p.write_bytes(b)
                break
            except requests.RequestException:
                if i == 3:
                    raise
                time.sleep(2**i)
    b = p.read_bytes()
    assert len(b) == end-start+1
    return dict(**desc,sha256=sha(b),pktidx=header(b,*job[:3]) if job[-1]<0 else "")


def load(stage):
    CACHE.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(fetch,jobs(stage)))
    dest = f"{stage}_ranges.csv"
    if (HERE/dest).exists():
        assert [r["sha256"] for r in rows] == [r["sha256"] for r in read(dest)]
    else:
        write(dest,rows)


def samples(stage,node,ch):
    raw = np.stack([np.fromfile(path(stage,node,k,ch),np.int8).reshape(N,2,2) for k in BLOCKS])
    x = raw.astype(np.float32)
    return x[...,0]+1j*x[...,1]


if __name__ == "__main__":
    load("A")
