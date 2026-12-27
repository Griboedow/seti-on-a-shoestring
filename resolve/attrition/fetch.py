"""Restrict the original IRSA cones to overlapping scans. Retrieve W2 mask FITS."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
import gzip
import io
import time
import requests
import threading
LOCAL = threading.local()
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
CACHE = HERE/"scratch"
PREV = HERE.parent/"remnant"
BASE = "https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/"
AWS = "https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/p1bm_frm/"


def save(d,name):
    text = d.to_csv(index=False,float_format="%.14g").encode()
    (HERE/name).write_bytes(gzip.compress(text,mtime=0))


def get_inputs():
    root = PROJECT/"five/remnant/scratch"
    inputs = []
    for r in pd.read_csv(root/"files.csv").query("run=='neo'").itertuples():
        data = gzip.decompress((root/(r.query[:16]+".csv.gz")).read_bytes())
        assert sha256(data).hexdigest()==r.sha256
        inputs.append(pd.read_csv(io.BytesIO(data),dtype={"cc_flags":str,"moon_masked":str}))
    d = pd.concat(inputs,ignore_index=True).rename(columns={"idx_in":"star"})
    scans = pd.read_csv(PREV/"scans.csv")
    d = d.merge(scans[["scan_id","visit","phase"]],on="scan_id",validate="many_to_one")
    candidates = d.groupby("star").scan_id.nunique()
    d = d[d.star.isin(candidates[candidates>=120].index)&(d.star>0)]
    coords = pd.read_csv(PROJECT/"floor/controls.csv")[["star","ra","dec"]]
    d = d.merge(coords.rename(columns={"ra":"a","dec":"b"}),on="star")
    dist = np.hypot((d.ra-d.a)*3600*np.cos(np.deg2rad(d.b)),(d.dec-d.b)*3600)
    ok = ((dist<=1.5)&(d.qual_frame>0)&(d.sso_flg==0)&(d.cc_flags.str[1]=="0")&
          (d.moon_masked.str[1]=="0")&(d.w2sat==0)&(d.w2rchi2<=5)&(d.w2sigmpro>0)&(d.mjd>=56658))
    d = d.assign(distance=dist)[ok].sort_values("distance").drop_duplicates(["star","scan_id","frame_num"])
    cols = ["star","scan_id","frame_num","mjd","w2mpro","w2sigmpro","visit","phase"]
    first = pd.read_csv(PREV/"frames.csv").assign(star=0).merge(scans[["scan_id","visit","phase"]])
    d = pd.concat([first[cols],d[cols]],ignore_index=True).sort_values(["star","mjd"])
    d["name"] = d.scan_id+d.frame_num.astype(str).str.zfill(3)+"-w2-msk-1b.fits.gz"
    print("Selected",d.star.nunique(),"stars,",len(d),"rows,",d.name.nunique(),"masks")
    return d


def path(name):
    for root in [PREV,HERE.parent/"visit",HERE]:
        p = root/"scratch"/name
        if p.exists():
            return p
    return CACHE/name


def fetch(name):
    file = path(name)
    key = f"{name[4:6]}/{name[:6]}/{name[6:9]}/{name}"
    if not file.exists():
        if not hasattr(LOCAL,"session"):
            LOCAL.session = requests.Session()
        for i,base in enumerate([AWS,BASE,AWS,BASE]):
            try:
                reply = LOCAL.session.get(base+key,timeout=(8,30))
                reply.raise_for_status()
                raw = reply.content
                assert len(raw)<2e6 and gzip.decompress(raw).startswith(b"SIMPLE")
                temporary = file.with_suffix(".part")
                temporary.write_bytes(raw)
                temporary.replace(file)
                time.sleep(.10)
                break
            except (requests.RequestException,AssertionError,OSError) as exc:
                if i==3:
                    print("Missing",name,str(exc)[:65])
                    return None
                time.sleep(i+.3)
    raw = file.read_bytes()
    return dict(name=name,aws=AWS+key,irsa=BASE+key,size=len(raw),sha256=sha256(raw).hexdigest())


if __name__=="__main__":
    CACHE.mkdir(exist_ok=True)
    data = get_inputs()
    save(data,"frames.csv.gz")
    hits = []
    with ThreadPoolExecutor(5) as pool:
        items = [pool.submit(fetch,s) for s in data.name.unique()]
        for n,job in enumerate(as_completed(items),1):
            item = job.result()
            if item:
                hits.append(item)
            if n%100==0:
                print(n,len(hits),time.strftime("%T"),flush=True)
    manifest = pd.DataFrame(hits).sort_values("name")
    if (HERE/"masks.csv.gz").exists():
        old = pd.read_csv(HERE/"masks.csv.gz").set_index("name")
        assert old.sha256.equals(manifest.set_index("name").loc[old.index,"sha256"])
    print("Available masks",len(manifest),manifest["size"].sum())
    save(manifest,"masks.csv.gz")
