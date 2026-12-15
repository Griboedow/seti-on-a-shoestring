"""Only fetch the precommitted intervals of the two published Arecibo FITS files."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np
import requests

ROOT=Path(__file__).resolve().parent
SCRATCH=ROOT/"scratch"
FILES=json.loads((ROOT/"inputs.json").read_bytes())


def sha(b):
    return hashlib.sha256(b).hexdigest()


def read(name):
    with (ROOT/name).open(encoding="utf-8",newline="") as src:
        return list(csv.DictReader(src))


def write(name,items):
    with (ROOT/name).open("w",encoding="utf-8",newline="") as dst:
        out=csv.DictWriter(dst,fieldnames=items[0],lineterminator="\n")
        out.writeheader()
        out.writerows(items)


def freeze(key,items,create=False):
    data={name:sha((ROOT/name).read_bytes().replace(b"\r\n",b"\n")) for name in items}
    path=ROOT/key
    if create and not path.exists():
        path.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    assert json.loads(path.read_bytes())==data


def initial(create=False):
    freeze("selection.json",["protocol.md","inputs.json","archive.py"],create)


def locked(create=False):
    initial()
    freeze("forecast_lock.json",["selection.json","receiver.py","A_ranges.csv","forecasts.csv","curvature_A.csv"],create)


def limits(r,key):
    if key=="header":
        return 0,2879
    n=r["nfreq"]*np.dtype(r["dtype"]).itemsize
    a,b=r["blocks"][key]
    return 2880+n*a,2880+n*b-1


def local(r,key):
    return SCRATCH/(r["pulsar"]+"_"+key+".bin")


def get(r,key):
    src=local(r,key)
    lo,hi=limits(r,key)
    if not src.exists():
        for trial in range(4):
            try:
                hdr={"Range":f"bytes={lo}-{hi}","Accept-Encoding":"identity"}
                with requests.get(r["url"],headers=hdr,stream=True,timeout=(10,60)) as resp:
                    resp.raise_for_status()
                    if resp.status_code!=206 or resp.headers.get("Content-Range")!=f"bytes {lo}-{hi}/{r['bytes']}":
                        raise requests.RequestException("Server did not return the exact interval")
                    b=resp.content
                    assert len(b)==hi-lo+1
                    src.write_bytes(b)
                    break
            except requests.RequestException:
                if trial==3:
                    raise
                time.sleep(2**trial)
    b=src.read_bytes()
    assert len(b)==hi-lo+1
    if key=="header":
        assert sha(b)==r["header_sha256"]
    return dict(pulsar=r["pulsar"],key=key,first=lo,last=hi,sha256=sha(b))


def load(r,key):
    a,b=r["blocks"][key]
    return np.fromfile(local(r,key),dtype=r["dtype"]).reshape(b-a,r["nfreq"]).astype(float)


if __name__=="__main__":
    SCRATCH.mkdir(exist_ok=True)
    pilot=sys.argv[1]=="A"
    if pilot:
        initial(True)
    else:
        assert sys.argv[1]=="BC"
        locked()
    rows=[get(r,key) for r in FILES for key in (("header","A") if pilot else ("B","C"))]
    dest="A_ranges.csv" if pilot else "BC_ranges.csv"
    if (ROOT/dest).exists():
        assert [{k:str(v) for k,v in row.items()} for row in rows]==read(dest)
    else:
        write(dest,rows)
    print("Authenticated exact ranges",sum(x["last"]-x["first"]+1 for x in rows))
