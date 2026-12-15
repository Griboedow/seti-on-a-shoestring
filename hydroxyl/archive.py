"""Define a fresh radio band for the HD 219134 b orbit bank."""
from pathlib import Path
from datetime import datetime,timezone
import hashlib,json,sys,time,traceback
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/"scratch"
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent))
sys.path.insert(0,str(ROOT.parent/"offcheck"))
from remote_h5 import cutout
from velocities.model import frequency_ratio

CENTER=1665500000.
STEP=20.
GRID=CENTER+STEP*np.arange(-5000,5001)
def utc():return datetime.now(timezone.utc)

def metadata():
    path=ROOT.parent/"eight"
    first=pd.read_csv(path/"archive.csv").merge(pd.read_csv(path/"headers.csv"),validate="one_to_one")
    first=first.sort_values(["session","part"]).reset_index(drop=True)
    first["split"]=np.where(first.part<4,"fit","third")
    extra=pd.read_csv(path/"ninth_archive.csv")
    extra["session"]=8
    extra["part"]=extra.ordinal
    extra["key"]=[f"june_{i}" for i in extra.ordinal]
    extra["split"]="june"
    cols="key session part split source tstart tsamp nt fch1 foff chunk url bytes md5".split()
    q=pd.concat([first[cols],extra[cols]],ignore_index=True)
    assert len(q)==55 and q.key.is_unique and q.url.is_unique
    t=q.tstart.to_numpy()[:,None]+(q.tsamp*q.nt).to_numpy()[:,None]*np.array([0.,.5,1.])/86400
    f=frequency_ratio(t,"b")*CENTER
    q["mid_MHz"]=f[:,1]/1.e6
    q["drift_Hz_s"]=(f[:,2]-f[:,0])/(q.nt*q.tsamp).to_numpy()
    q["width"]=2*np.ceil(.170/abs(q.foff)).astype(int)
    ix=np.rint((q.mid_MHz-q.fch1)/q.foff).astype(int)
    q["blocks"]=(ix+q.width//2)//q.chunk-(ix-q.width//2+1)//q.chunk+1
    assert (q.blocks.between(1,2)).all()
    return q

def extract(r):
    path=SCR/(r.key+".npz")
    if not path.exists():
        f,y,h=cutout(r._asdict(),r.mid_MHz,channels=r.width,rows=range(r.nt),
                     cache=SCR/"ranges",limit=310000000)
        assert abs(h["tstart"]-r.tstart)<1.e-9 and h["nt"]==r.nt
        assert h["source_name"].upper()==r.source.upper()
        assert y.shape==(r.nt,r.width) and np.isfinite(y).all()
        assert np.allclose(np.diff(f),-r.foff,rtol=1.e-6,atol=1.e-11)
        assert min(r.mid_MHz-f[0],f[-1]-r.mid_MHz)>.16998
        rec=dict(key=r.key,integrations=len(y),channels=len(f),first_MHz=f[0],last_MHz=f[-1],
                 sha256=hashlib.sha256(y.astype("<f4").tobytes()).hexdigest())
        with path.with_suffix(".tmp").open("wb") as stream:
            np.savez(stream,power=y,frequency=f*1.e6)
        path.with_suffix(".json").write_text(json.dumps(rec))
        path.with_suffix(".tmp").replace(path)
        print(utc().isoformat(timespec="seconds"),r.key,r.source,h["downloaded_bytes"],flush=True)
        time.sleep(22.)
    return json.loads(path.with_suffix(".json").read_text())

def run(split):
    if split!="fit":
        assert (ROOT/"predictions.csv").exists() and (ROOT/"lock.json").exists()
    q=pd.read_csv(ROOT/"forecast.csv")
    records=[]
    for r in q[q.split==split].itertuples(index=False):
        for attempt in range(4):
            try:
                if "--campaign" in sys.argv and utc()>=datetime(2026,12,16,0,0,tzinfo=timezone.utc):return
                records.append(extract(r))
                break
            except Exception:
                traceback.print_exc()
                if attempt==3:raise
                time.sleep(60*(attempt+1))
    pd.DataFrame(records).to_csv(ROOT/f"{split}_files.csv",index=False,lineterminator="\n")
    print(split,"complete",len(records),flush=True)

if __name__=="__main__":
    if "--forecast" in sys.argv:
        q=metadata()
        print(q.groupby("split").agg({"key":"size","mid_MHz":["min","max"],"blocks":"sum","drift_Hz_s":["min","max"]}))
        q.to_csv(ROOT/"forecast.csv",index=False,lineterminator="\n")
    else:run(sys.argv[1])
