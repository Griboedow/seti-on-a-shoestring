"""Read the published stars and choose local WISE field comparisons before retrieving time series."""
from pathlib import Path
import hashlib,html,io,re,time,sys
import requests
import pandas as pd
import numpy as np
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT=Path(__file__).resolve().parent
SCR=ROOT/"scratch"
SCR.mkdir(exist_ok=True)
TAP="https://irsa.ipac.caltech.edu/TAP/sync"
GITHUB="https://raw.githubusercontent.com/contardog/NotATechnosignatureSearch/fc257c9c3fd54f4edb7e94d61cc5b9a20b27bc2b/"
EDD="https://arxiv.org/html/2607.06684v1"
HTTP=requests.Session()
HTTP.mount("https://",HTTPAdapter(max_retries=Retry(total=4,backoff_factor=2.,
        status_forcelist=[429,500,502,503,504])))

def source(url,filename,sha=None):
    p=SCR/filename
    if not p.exists():
        r=HTTP.get(url,timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    data=p.read_bytes()
    if sha:assert hashlib.sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==sha
    return data

def candidates():
    a=pd.read_csv(io.BytesIO(source(GITHUB+"53candidates_allcol.csv","all.csv",
                    "e5fd4b6c538c2ab82705c0179e3bb4f6277e21bd")),dtype={"Gaia DR3 source ID":str})
    data=[]
    for i,r in a.iterrows():
        data.append(dict(field=f"C{i+1:02d}",sample="candidate",name=str(r["Gaia DR3 source ID"]),
                     ra=r.ra_gaia,dec=r.dec_gaia,pmra=r.pmra,pmdec=r.pmdec,epoch=2016.))
    doc=source(EDD,"dust.html").decode()
    table=re.findall(r"<table\b[^>]*>.*?</table>",doc,re.S)[1]
    for i,row in enumerate(re.findall(r"<tr\b[^>]*>.*?</tr>",table,re.S)[1:]):
        cols=[html.unescape(re.sub("<[^>]+>","",u)).strip() for u in re.findall(r"<td\b[^>]*>(.*?)</td>",row,re.S)]
        code=cols[0]
        match=re.fullmatch(r"J(\d\d)(\d\d)(\d\d\.\d+)([+\-−])(\d\d)(\d\d)(\d\d\.\d+)",code)
        assert match,code
        h,m,s,sg,d,n,b=match.groups()
        ra=(int(h)+int(m)/60+float(s)/3600)*15.
        de=(int(d)+int(n)/60+float(b)/3600)*(1. if sg=="+" else -1.)
        data.append(dict(field=f"D{i+1:02d}",sample="disk",name=cols[1],ra=ra,dec=de,pmra=0.,pmdec=0.,epoch=2010.5))
    q=pd.DataFrame(data)
    assert len(q)==69 and q.name.is_unique and q.notna().all().all()
    return q

def query(positions,table,columns,radius,where="",prefix="sky"):
    coords=positions[["ra","dec"]].copy()
    coords.columns=["ra_in","dec_in"]
    coords.insert(0,"idx_in",np.arange(len(coords))+1)
    data=coords.to_csv(index=False,float_format="%.9f",lineterminator="\n").encode()
    sql=(f"SELECT {columns},TAP_UPLOAD.pos.idx_in FROM {table},TAP_UPLOAD.pos "
           f"WHERE CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,TAP_UPLOAD.pos.dec_in,{radius:.10f}))=1 "+where)
    sig=hashlib.sha256(data+sql.encode()).hexdigest()[:16]
    p=SCR/f"{prefix}_{sig}.csv"
    if not p.exists():
        for i in range(4):
            try:
                reply=HTTP.post(TAP,data=dict(QUERY=sql,FORMAT="csv",LANG="ADQL",REQUEST="doQuery",
                        UPLOAD="pos,param:table",MAXREC="150000"),files={"table":("pos.csv",data,"text/csv")},timeout=210)
                reply.raise_for_status()
                if not reply.content.startswith(b"ra,"):raise ValueError(reply.text[:220])
                if len(reply.content.splitlines())>=150001:raise RuntimeError("Result limit reached")
                p.write_bytes(reply.content)
                print(p.name,len(reply.content),flush=True)
                break
            except Exception:
                if i==3:raise
                time.sleep(20*(i+1))
        time.sleep(3)
    v=pd.read_csv(p,dtype={k:str for k in ["cc_flags","ph_qual","scan_id","moon_masked","designation"]})
    assert v.idx_in.between(1,len(coords)).all()
    return v

def field_catalog(q):
    result=[]
    for j in range(0,len(q),10):
        group=q.iloc[j:j+10].copy()
        group.ra+=(2010.5-group.epoch)*group.pmra/(3.6e6*np.cos(np.deg2rad(group.dec)))
        group.dec+=(2010.5-group.epoch)*group.pmdec/3.6e6
        g=query(group,"allwise_p3as_psd","ra,dec,designation,w1mpro,w2mpro,w1snr,w2snr,cc_flags,ext_flg,nb,w1rchi2,w2rchi2",
                  8./60.,"AND w1mpro<16.5 AND w2mpro<16.0","mean")
        for i,h in enumerate(group.itertuples()):
            a=g[g.idx_in==i+1].copy()
            a["sep"]=np.hypot((a.ra-h.ra)*np.cos(np.deg2rad(h.dec)),a.dec-h.dec)*3600
            a=a.sort_values(["sep","designation"])
            if len(a)==0 or a.sep.iloc[0]>2.5:
                print("Missing",h.field,flush=True)
                continue
            t=a.iloc[0]
            keep=a[(a.sep>25.)&(a.cc_flags=="0000")&(a.ext_flg==0)&(a.nb==1)&
                (a.w1rchi2<2)&(a.w2rchi2<2)&a.w1mpro.between(8.15,15.)&a.w2mpro.between(7.10,14.5)&
                (a.w1snr>=20)&(a.w2snr>=15)&((a.w1mpro-a.w2mpro).abs()<.35)].copy()
            keep["cost"]=((keep.w1mpro-t.w1mpro)**2+(keep.w2mpro-t.w2mpro)**2+(keep.sep/600.)**2)
            chosen=keep.sort_values(["cost","designation"]).head(12)
            local=pd.concat([a.iloc[[0]],chosen],ignore_index=True)
            local["field"]=h.field
            local["slot"]=np.arange(len(local))
            local["name"]=h.name
            local["sample"]=h.sample
            result.append(local)
        if "--one" in sys.argv:break
    return pd.concat(result,ignore_index=True).drop(columns=["idx_in"])

if __name__=="__main__":
    q=candidates()
    print(q.iloc[[0,52,53,-1]].to_string(index=False),flush=True)
    if "--catalog" in sys.argv or "--one" in sys.argv:
        stars=field_catalog(q)
        print(stars.groupby("field").size().describe(),flush=True)
        if "--one" not in sys.argv:
            q.to_csv(ROOT/"cohort.csv",index=False,lineterminator="\n")
            stars.to_csv(ROOT/"fields.csv",index=False,lineterminator="\n")
