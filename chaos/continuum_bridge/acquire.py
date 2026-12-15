"""Range-only intake for the 3C286 and OQ208 records in the same JIVE project."""
import hashlib
import io
import json
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
sys.path.insert(0,str(HERE.parent/"maser_gap"))
from archive import ROOT, LENGTH, STRIDE, START, RECORD, BASELINES, headers

# IDI part, first 1-based row, number of reads, source ID and start in UTC seconds.
WINDOWS = {"polar": (1,50781,32,3,21*3600+10*60+8.125),
           "null":  (1,54669,24,4,21*3600+19*60+.125),
           "off_A": (1,55641,128,4,21*3600+20*60+48.125),
           "off_B": (2,23338,128,4,23*3600+11*60+37.125),
           "on_A":  (2,29242,128,3,23*3600+23*60+49.125),
           "on_B":  (3,3743,128,3,25*3600+31*60+49.125)}
PLAN = ["protocol.md","acquire.py","../maser_gap/archive.py","../gap_bridge/protocol.md",
        "../gap_bridge/receiver.py","../gap_bridge/experiment.py","../gap_clock/signals.py",
        "../gap_clock/pump.npz"]
PILOT = ["plan.json","calibration_plan.json","polar.npz","null.npz","polar_ranges.json","null_ranges.json","pilot.json"]


def record(path, value):
    out = HERE/path
    if not out.exists():
        out.write_bytes((json.dumps(value,indent=2,allow_nan=False)+"\n").encode())
    assert json.loads(out.read_text()) == value


def seal(path, names, create=False):
    hashes = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if not key.endswith(".npz"):
            b = b.replace(b"\r\n",b"\n")
        hashes[key] = hashlib.sha256(b).hexdigest()
    if create:
        record(path,hashes)
    assert json.loads((HERE/path).read_text())==hashes


def segments(stage):
    part, row, count, _, _ = WINDOWS[stage]
    start = START+(row-1)*STRIDE
    pieces = [(f"header{part}",0,START)]
    pieces += [(f"{stage}_{i:03}",start+36*STRIDE*i,36*STRIDE*min(16,count-i))
               for i in range(0,count,16)]
    return [dict(name=name+".bin",url=ROOT+str(part),start=a,length=b,total=LENGTH)
            for name,a,b in pieces]


def fetch(r,online):
    name = r["name"]
    dest = SCR/name
    if name.startswith("header"):
        previous = HERE.parent/"maser_gap"/"scratch"/name
        if previous.exists() and not dest.exists():
            dest = previous
    a,b = r["start"],r["start"]+r["length"]-1
    assert 0<=a<=b<LENGTH
    if not dest.exists():
        if not online:
            raise FileNotFoundError(dest)
        import requests
        SCR.mkdir(exist_ok=True)
        for tries in range(4):
            time.sleep(1.05*2**tries)
            try:
                opts = {"Range":f"bytes={a}-{b}","Accept-Encoding":"identity"}
                with requests.get(r["url"],stream=True,headers=opts,timeout=(15,75)) as response:
                    if response.status_code!=206 or response.headers.get("Content-Range")!=f"bytes {a}-{b}/{LENGTH}":
                        raise IOError("Expected exact HTTP 206 interval")
                    body = response.content
                    if len(body)!=r["length"]:
                        raise IOError("Truncated interval")
                    dest.write_bytes(body)
                    break
            except OSError:
                if tries==3:
                    raise
    buf = dest.read_bytes()
    assert len(buf)==r["length"]
    r["sha256"] = hashlib.sha256(buf).hexdigest()
    return buf


def check_header(buf):
    import warnings
    from astropy.io import fits
    headers(buf)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="File may have been truncated")
        with fits.open(io.BytesIO(buf)) as f:
            s = f["SOURCE"].data
            assert [(i["SOURCE_ID"],i["SOURCE"]) for i in s[2:4]]==[(3,"3C286"),(4,"OQ208")]
            assert abs(s[2]["RAAPP"]+157.21174)<.00003 and abs(s[2]["DECAPP"]-30.51103)<.00002
            g = f["ARRAY_GEOMETRY"]
            assert list(g.data["MNTSTA"][:2])==[0,1]
            np.testing.assert_allclose(g.data["STABXYZ"][0],[3822625.9296,-154105.4893,5086486.1278],atol=.01,rtol=0)
            assert min(abs(g.header["GSTIA0"]-v) for v in (255.1164211391,256.1020660592))<.00001
            assert abs(g.header["DEGPDY"]-360.9856457269)<.00001


def extract(stage,online):
    _,_,count,source,epoch = WINDOWS[stage]
    manifest = segments(stage)
    check_header(fetch(manifest[0],online))
    tags, vis = [], []
    for i,rec in enumerate(manifest[1:]):
        x = np.frombuffer(fetch(rec,online),dtype=RECORD).reshape(-1,36)
        assert np.all(x["sec"]==4) and np.all(x["freq"]==1) and np.all(x["src"]==source)
        assert np.all(x["bl"]==BASELINES) and np.all(x["uvw"][:,[0,8]]==0)
        t = ((x["day"]-2453893.5)+x["time"])*86400
        assert np.all(abs(t-(epoch+4*(16*i+np.arange(len(x))))[:,None])<.0001)
        tags.append(t[:,[0,8]])
        vis.append(x["vis"][:,[0,8],32:480].astype(np.float32))
        if online:
            print(stage,i+1,"/",len(manifest)-1,flush=True)
    if online:
        record(stage+"_ranges.json",manifest)
    assert json.loads((HERE/(stage+"_ranges.json")).read_text())==manifest
    assert sum(map(len,vis))==count
    return np.concatenate(tags), np.concatenate(vis)


def groups(t,vis):
    ok = np.isfinite(vis).all(axis=(2,3,4)) & (vis[...,2]>0).all(axis=(2,3))
    z = vis[...,0].astype(float)+1j*vis[...,1]
    z = z.reshape(len(t),2,16,28,4).mean(axis=3)
    ok &= (z[...,:2].real>0).all(axis=(2,3))
    return dict(times=t,products=np.where(ok[:,:,None,None],z,0.),valid=ok)


def read(stage,online=False,raw=False):
    path = HERE/(stage+".npz")
    if online or raw:
        original = groups(*extract(stage,online))
        if online and not path.exists():
            np.savez_compressed(path,**original)
    with np.load(path) as a:
        d = dict(a)
    for value, expected in zip(json.loads((HERE/(stage+"_ranges.json")).read_text()),segments(stage),strict=True):
        assert len(value.pop("sha256"))==64 and value==expected
    _,_,count,_,epoch = WINDOWS[stage]
    assert d["times"].shape==(count,2) and d["valid"].shape==(count,2)
    assert np.all(abs(d["times"]-(epoch+4*np.arange(count))[:,None])<.0001)
    assert d["products"].shape==(count,2,16,4) and np.isfinite(d["products"]).all()
    if online or raw:
        for key in d:
            np.testing.assert_array_equal(d[key],original[key])
    return d


def normalize(d):
    z = d["products"]
    denom = np.sqrt(np.where(d["valid"][:,:,None],z[...,0].real*z[...,1].real,1.))
    return np.where(d["valid"][:,:,None],z[...,2].conj()/denom,np.nan)


def calibrate(on,off):
    a,b = [np.nanmean(normalize(d),axis=0) for d in (on,off)]
    n,m = [d["valid"].sum(axis=0) for d in (on,off)]
    amp = abs(a-b).mean(axis=1)
    info = dict(valid_polar=n.tolist(),valid_null=m.tolist(),aligned=amp.tolist(),
                qualified=bool(min(n.min(),m.min())>=20 and amp.min()>=.005))
    return info,b,np.exp(-1j*np.angle(a-b))


if __name__=="__main__":
    seal("calibration_plan.json",PLAN,True)
    result,_,_ = calibrate(read("polar",True),read("null",True))
    record("pilot.json",result)
    seal("pilot_lock.json",PILOT,True)
    print(result)
