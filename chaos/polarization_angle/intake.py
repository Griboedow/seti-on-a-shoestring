"""Continuations of GBT two-bit streams. PKTIDX runs across file boundaries."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import sys
import time
import numpy as np
import pandas as pd
import requests
from angle import compact

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
sys.path.insert(0,str(HERE.parent/"maser_targets"))
import source as raw

FIELD = ("W3","HIP9480")
SEQ = {"A":1,"B":6,"C":12}
LINES = ("1665","1667")
PLAN = ["protocol.md","files.csv","intake.py","angle.py","experiment.py",
        "../maser_targets/source.py","../maser_targets/forecast.json"]
LOCK = ["plan.json","A_W3.npz","A_W3_ranges.csv","forecast.json"]
N = 516608*64//1024
MIXERS = {r["line"]:r for r in json.loads((raw.HERE/"forecast.json").read_text())
          if r["line"] in LINES}


def pin(name,files,create=False):
    d = {}
    for key in files:
        b = (HERE/key).read_bytes()
        d[key] = raw.sha(b if key.endswith(".npz") else b.replace(b"\r\n",b"\n"))
    f = HERE/name
    if not f.exists() and create:
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert d==json.loads(f.read_text())


def save(stem,df):
    f = HERE/(stem+".csv")
    if not f.exists():
        df.to_csv(f,index=False,lineterminator="\n",float_format="%.13g")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=2.e-6)


def record(stage,field):
    rows = pd.read_csv(HERE/"files.csv")
    row, = rows[(rows.stage==stage)&(rows.target==field)].to_dict("records")
    assert row["seq"]==SEQ[stage] and row["node"]==3
    return row


def advance(stage):
    return (SEQ[stage]-1)*128*516608//1024


def jobs(stage,field):
    r = record(stage,field)
    for k in range(16,80):
        for ch in (-1,7):
            yield r,k,ch


def path(r,k,ch):
    return SCR/f"{r['id']}_{k}_{ch}.bin"


def fetch(job,offline=False):
    r,k,ch = job
    lo,hi = raw.offsets(*job)
    f = path(*job)
    if not f.exists() and not offline:
        for i in range(5):
            try:
                h = {"Range":f"bytes={lo}-{hi}","Accept-Encoding":"identity"}
                with requests.get(r["url"],headers=h,stream=True,timeout=(12,45)) as response:
                    response.raise_for_status()
                    if response.status_code!=206 or response.headers.get("Content-Range")!=f"bytes {lo}-{hi}/{r['size']}":
                        raise IOError("Expected exact partial response")
                    b = response.content
                if len(b)!=hi-lo+1:
                    raise IOError("Truncated recording")
                tmp = f.with_suffix(".part")
                tmp.write_bytes(b)
                tmp.replace(f)
                break
            except OSError:
                if i==4:
                    raise
                time.sleep(2**i)
    b = f.read_bytes()
    assert len(b)==hi-lo+1
    packet = raw.header(r,r["seq"]*128+k,b) if ch<0 else -1
    return dict(id=int(r["id"]),block=k,channel=ch,first=lo,last=hi,packet=packet,sha256=raw.sha(b))


def reduce(stage,field):
    r = record(stage,field)
    parts = {k:[] for k in LINES}
    for lo in range(16,80,8):
        blob = b"".join(path(r,k,7).read_bytes() for k in range(lo,lo+8))
        x = raw.decode(blob,True).reshape(-1,1024,2)
        for key,row in MIXERS.items():
            f = np.array([row[k] for k in ("mixer_hz","guard1_hz","guard2_hz")])
            omega = (-2j*np.pi/raw.FS)*f[:,None]
            w = np.exp(omega*np.arange(1024))/1024
            y = np.einsum("tip,fi->fpt",x,w,optimize=False)
            t = (lo-16)*516608+1024*np.arange(len(x))
            y *= np.exp(omega[:,None,:]*t)
            parts[key].append(y.astype(np.complex64))
    out = {k:np.concatenate(v,axis=-1) for k,v in parts.items()}
    assert all(v.shape==(3,2,N) for v in out.values())
    return compact(out)


def load(stage,field):
    with np.load(HERE/f"{stage}_{field}.npz") as f:
        return {k:f[k] for k in f.files}


def get(stage,field):
    pilot = stage=="A" and field=="W3"
    pin("plan.json",PLAN,pilot)
    if not pilot:
        pin("lock.json",LOCK)
    SCR.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows = list(pool.map(fetch,jobs(stage,field)))
    save(f"{stage}_{field}_ranges",pd.DataFrame(rows))
    reduced = reduce(stage,field)
    f = HERE/f"{stage}_{field}.npz"
    if not f.exists():
        np.savez_compressed(f,**reduced)
    for k,x in load(stage,field).items():
        np.testing.assert_allclose(x,reduced[k],rtol=1.e-6,atol=2.e-8)
    print(stage,field,len(rows),flush=True)
