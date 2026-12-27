"""Fetch the Gaia clock sample, then request small WISE cones one release at a time."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import gzip

import sys
import time
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord

ROOT=Path(__file__).resolve().parent
SCR=ROOT/"scratch"
SCR.mkdir(exist_ok=True)
ID="source_id"
TABLE={"catalog":"allsky_4band_p3as_psd","train":"allsky_4band_p1bs_psd",
       "test":"allsky_3band_p1bs_psd","merged":"allwise_p3as_psd"}
DTYPE={"var_flg":str,"cc_flags":str,"ph_qual":str,"scan_id":str,"moon_masked":str}


def save(t,name):
    data=t.to_csv(index=False,float_format="%.16g",lineterminator="\n").encode()
    (ROOT/name).write_bytes(gzip.compress(data,mtime=0) if name.endswith(".gz") else data)


def read(name):
    return pd.read_csv(ROOT/name,dtype=DTYPE)


def download_gaia():
    path=SCR/"opt.csv"
    if not path.exists():
        r=requests.post("https://gea.esac.esa.int/tap-server/tap/async",data=dict(
            REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=200000,PHASE="RUN",
            QUERY=(ROOT/"optical.adql").read_text().strip()),timeout=50,allow_redirects=False)
        r.raise_for_status()
        url=r.headers["Location"].replace("http://","https://")
        for _ in range(90):
            time.sleep(10)
            r=requests.get(url+"/phase",timeout=30)
            r.raise_for_status()
            if r.text.strip()=="COMPLETED":
                r=requests.get(url+"/results/result",timeout=180)
                r.raise_for_status()
                assert r.content.startswith(b"source_id,")
                path.write_bytes(r.content)
                break
            if r.text.strip() in ["ERROR","ABORTED"]:
                raise RuntimeError(url)
    d=pd.read_csv(path)
    assert d.source_id.is_unique and len(d)==27204
    for component in ("primary","secondary"):
        d.columns=d.columns.str.replace("derived_"+component+"_ecl_",component[0]+"_",regex=False)
    d=d[(d.frequency_error>0)&(d.frequency_error<=.00001)&d.frequency.between(.6,7)
        &(d.global_ranking>=.4)&d.pmra.notna()&d.pmdec.notna()].copy()
    print(len(d),"meet clock and motion cuts")
    d["lon"]=SkyCoord(d.ra.values,d.dec.values,unit="deg").barycentrictrueecliptic.lon.degree%180
    d=d[d.lon.between(30,108)&(abs(d.ecl_lat)<=85)].copy()
    print(len(d),"inside broad longitude and latitude limits")
    old=pd.read_csv(ROOT.parents[1]/"magnetic/sample.csv").dropna(subset=["ra","dec"])
    known=SkyCoord(list(old.ra)+[91.3742249],list(old.dec)+[60.8206233],unit="deg")
    distance=SkyCoord(d.ra.values,d.dec.values,unit="deg").match_to_catalog_sky(known)[1].arcsec
    d=d[(distance>10)&~d.source_id.isin(old.source_id)&(d.source_id!=1005873614080407296)]
    save(d.sort_values(ID),"optical.csv.gz")
    print(len(d),"retained",flush=True)


def coords(d,yr):
    dt=yr-d.ref_epoch
    pos=pd.DataFrame({"ra_in":(d.ra+dt*d.pmra/3.6e6/np.cos(np.radians(d.dec)))%360,
                      "dec_in":d.dec+dt*d.pmdec/3.6e6})
    pos.insert(0,"idx_in",np.arange(1,len(d)+1))
    return pos


def get_columns(stage):
    if stage in ("catalog","merged"):
        return "ra dec designation var_flg cc_flags ph_qual w3mpro w2mpro w3sat w2sat nb".split()
    band="w3" if stage=="train" else "w2"
    return ("ra dec mjd scan_id frame_num cc_flags moon_masked qual_frame sso_flg nb".split()+
            [band+k for k in ("flux","sigflux","sat","mpro","sigmpro","rchi2")])


def request(stage,d,key):
    cols=get_columns(stage)
    epoch=dict(catalog=2010.35,train=2010.35,test=2010.7,merged=2010.5)[stage]
    csv=coords(d,epoch).to_csv(index=False,float_format="%.9f",lineterminator="\n").encode()
    q=(f"SELECT {','.join(cols)},TAP_UPLOAD.pos.idx_in FROM {TABLE[stage]} WHERE "
       "CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,0.00111111111))=1")
    digest=sha256(q.encode()+csv).hexdigest()
    file=SCR/(stage+"_"+digest[:18]+".csv.gz")
    split=file.with_suffix(".split")
    if not split.exists():
        for attempt in range(4):
            try:
                if not file.exists():
                    time.sleep(1.5+8*attempt)
                    r=requests.post("https://irsa.ipac.caltech.edu/TAP/sync",data=dict(
                        REQUEST="doQuery",LANG="ADQL",QUERY=q,FORMAT="csv",UPLOAD="pos,param:table",MAXREC=100000),
                        files={"table":("pos.csv",csv,"text/csv")},timeout=(12,140))
                    r.raise_for_status()
                    if not r.content.startswith(b"ra,"):raise RuntimeError(r.text[:480])
                    file.write_bytes(gzip.compress(r.content,mtime=0))
                t=pd.read_csv(file,dtype=DTYPE)
                if len(t)>=100000:break
                assert list(t)==cols+["idx_in"] and t.idx_in.between(1,len(d)).all()
                t[ID]=d.source_id.to_numpy()[t.idx_in.to_numpy(dtype=int)-1]
                print(time.strftime("%T",time.gmtime()),stage,key,len(d),len(t),flush=True)
                return [t.drop(columns="idx_in")], [dict(block=key,query=digest,stars=len(d),rows=len(t))]
            except requests.RequestException as e:
                print(stage,key,attempt,type(e).__name__,flush=True)
                if isinstance(e,requests.Timeout) and len(d)>=30:break
    if len(d)<5:raise RuntimeError("Failed "+key)
    split.touch()
    m=len(d)//2
    a,b=request(stage,d.iloc[:m],key+"a")
    c,e=request(stage,d.iloc[m:],key+"b")
    return a+c,b+e


def retrieve(stage):
    if stage=="test":locked("forecast.sha256")
    if stage=="merged":locked("validation.sha256")
    d=read("optical.csv.gz")
    if stage!="catalog":
        d=d[d.source_id.isin(read("sample.csv").source_id)]
    size=350 if stage in ("catalog","merged") else 65
    requests_in=[(stage,d.iloc[i:i+size],f"b{i//size:03d}") for i in range(0,len(d),size)]
    data,meta=[],[]
    with ThreadPoolExecutor(2) as p:
        for t,m in p.map(lambda x:request(*x),requests_in):
            data+=t
            meta+=m
    rows=pd.concat(data).sort_values([ID,"ra","dec"] if stage in ("catalog","merged")
                                     else [ID,"mjd","scan_id","frame_num","ra","dec"])
    save(rows,stage+".csv.gz")
    save(pd.DataFrame(meta),stage+"_files.csv")


def locked(name):
    for line in (ROOT/name).read_text().splitlines():
        key,file=line.split()
        assert sha256((ROOT/file).read_bytes()).hexdigest()==key,file


if __name__=="__main__":
    for item in sys.argv[1:]:
        if item=="optical":download_gaia()
        else:retrieve(item)
