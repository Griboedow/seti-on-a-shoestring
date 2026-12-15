"""Match published coordinates to public baseband metadata. Never open voltages."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import csv
import json
from astropy.coordinates import SkyCoord
import requests
from source import CACHE, FS, INDEX, offsets, read, sha, write

QUERIES={"LOH":(1500,1825),"OH4":(4590,4930),"OH6":(5850,6200),"m67":(6550,6780),
         "hi":(10500,15000),"hi22":(15000,100000),"h22":(21900,22600),"parkes":None}
VIZ="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CATS={"glo-catalog":"J/A+A/666/A59/catalog","meth":"J/ApJS/241/18/table6",
      "mmb":"VIII/96","oh":"J/A+A/582/A68","qiao":"J/ApJ/928/129",
      "OH6set":"J/MNRAS/461/136","nOH":"J/A+AS/98/589"}
GROUPS=[("LOH","oh",1),("LOH","nOH",5),("LOH","qiao",1),("OH4","qiao",1),
        ("OH6","OH6set",1),("m67","glo-catalog",1),("m67","meth",1),("m67","mmb",1)]
# Suppress known fields only when tabulating alternatives to the earlier OH work.
PREVIOUS={"W3","DIAG_W3OH","DIAG_W75S","DIAG_S269"}
ALIASES=("W75N","ON1","SGR_B2","CIT3","NGC7027","W3OH_OFF","W49N","W51M","ORION-KL")


def request(name):
    if name.startswith("label_"):
        return INDEX,{"target":name[6:],"limit":30000},".json"
    if name in CATS:
        return VIZ,{"-source":CATS[name],"-out.max":"unlimited","-out.add":"_RAJ,_DEJ",
                    "-out.form":"mini"},".tsv"
    band=QUERIES[name]
    extra={"freq-start":band[0],"freq-end":band[1]} if band else {"telescopes":"Parkes"}
    return INDEX,{"target":"","file-types":"baseband data",**extra,"limit":30000},".json"


def download(name):
    url,params,suffix=request(name)
    p=CACHE/(name+suffix)
    if p.exists():
        return
    resp=requests.get(url,params=params,timeout=60)
    resp.raise_for_status()
    if suffix==".json":
        assert resp.json()["result"]=="success"
    else:
        assert b"#Table" in resp.content
    p.write_bytes(resp.content)


def catalog(key,tab,query):
    t=(CACHE/(key+".tsv")).read_text(encoding="utf-8").split("#Table")[tab]
    lines=[x for x in t.splitlines() if x and not x.startswith("#")][1:]
    assert lines[0].startswith("_RAJ2000\t")
    data=list(csv.DictReader([lines[0],*lines[3:]],delimiter="\t"))
    if key=="oh":
        data=[r for r in data if r["Flag"].strip()!="<"]
    if key=="qiao":
        if query=="LOH":
            data=[r for r in data if "1665" in r["PrevDet"] or "1720" in r["PrevDet"]]
        else:
            data=[r for r in data if int(r["OH"])>0]
    return data


def summaries():
    archive={}
    overview=[]
    for q in QUERIES:
        data=json.loads((CACHE/(q+".json")).read_bytes())
        assert data["result"]=="success"
        vals=sorted(data["data"],key=lambda r:r["id"])
        assert len({r["id"] for r in vals})==len(vals)<30000
        assert all(r["file_type"]=="baseband data" for r in vals)
        archive[q]=vals
        url,params,_=request(q)
        coords={(r["target"].strip(),r["ra"],r["decl"]) for r in vals}
        freq=sorted({r["center_freq"] for r in vals})
        overview.append(dict(query=q,files=len(vals),labels=len({p[0] for p in coords}),
                             label_positions=len(coords),centers_mhz=" ".join(map(str,freq)),
                             ids_sha256=sha(",".join(str(r["id"]) for r in vals).encode()),
                             url=requests.Request("GET",url,params=params).prepare().url))
    near=[]
    for q,key,tab in GROUPS:
        ref=catalog(key,tab,q)
        labels={"nOH":"IRAS","OH6set":"MMBOH"}
        src=SkyCoord([float(x["_RAJ2000"]) for x in ref],
                     [float(x["_DEJ2000"]) for x in ref],unit="deg")
        rows=[r for r in archive[q] if r["target"].strip() not in PREVIOUS]
        obs=SkyCoord([r["ra"] for r in rows],[r["decl"] for r in rows],unit="deg")
        ix,dist,_=obs.match_to_catalog_sky(src)
        seen=set()
        arcmin=dist.arcmin
        for i in sorted(range(len(rows)),key=lambda i:(arcmin[i],rows[i]["id"])):
            name=rows[i]["target"].strip()
            if name in seen:
                continue
            seen.add(name)
            star=ref[ix[i]]
            near.append(dict(query=q,catalog=CATS[key],table=tab,records=len(ref),rank=len(seen),
                             target=name,id=rows[i]["id"],ra=rows[i]["ra"],dec=rows[i]["decl"],
                             source=star[labels.get(key,"Name")].strip(),
                             source_ra=star["_RAJ2000"],source_dec=star["_DEJ2000"],
                             arcmin=round(dist.arcmin[i],6)))
            if len(seen)==3:
                break
    return overview,near


def reserve():
    for r in read("files.csv"):
        n=int(r["block"])//64//(4 if int(r["node"])==4 else 1)
        yield dict(id=r["id"],target=r["target"],node=r["node"],first_block=10,last_block=127,
                   first_byte=offsets(r,10,-1)[0],last_byte=int(r["size"])-1,
                   native_steps_per_block=n,seconds_per_channel=118*n/FS)


def aliases():
    for label in ALIASES:
        key="label_"+label
        data=json.loads((CACHE/(key+".json")).read_bytes())
        assert data["result"]=="success"
        rows=data["data"]
        url,params,_=request(key)
        yield dict(label=label,records=len(rows),
                   raw=sum(x["file_type"]=="baseband data" for x in rows),
                   hdf5=sum(x["file_type"]=="HDF5" for x in rows),
                   raw_centers_mhz=" ".join(map(str,sorted({x["center_freq"] for x in rows
                                                           if x["file_type"]=="baseband data"}))),
                   ids=" ".join(map(str,sorted(x["id"] for x in rows))),
                   url=requests.Request("GET",url,params=params).prepare().url)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch",action="store_true",help="download missing metadata to scratch")
    if p.parse_args().fetch:
        CACHE.mkdir(exist_ok=True)
        with ThreadPoolExecutor(3) as pool:
            list(pool.map(download,[*QUERIES,*CATS,*("label_"+name for name in ALIASES)]))
    overview,near=summaries()
    write("inventory.csv",overview)
    write("nearest.csv",near)
    write("reserve.csv",list(reserve()))
    write("aliases.csv",list(aliases()))
