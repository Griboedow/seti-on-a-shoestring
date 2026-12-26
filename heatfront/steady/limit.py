"""Cross-frequency limits on steady compact components for bright VLASS matches."""
from collections import Counter
import csv
from datetime import datetime
import hashlib
from pathlib import Path
import math
import time

import requests

ROOT = Path(__file__).resolve().parent
DIGESTS = {
    "stars.dat":"be96f1750269b52840e9d27de6f2b0e68010645baf155906b7672046b2868aaa",
    "radio.dat":"35d47d600cc0fba57ddc5aa864ed7c3590e9c23c64c271d3881cc383ee78db38"
}


def get(name):
    cached = ROOT.parents[1]/"radiofront"/"scratch"/name
    path = cached if cached.exists() else ROOT/"scratch"/name
    if not path.exists():
        r = requests.get(f"https://zenodo.org/records/23875628/files/{name}?download=1",timeout=(15,120))
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==DIGESTS[name]
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(r.content)
        time.sleep(2)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==DIGESTS[name]
    return path


def extract(stars):
    names = {r["gaia"]:r["name"] for r in stars}
    matched = {}
    counts = Counter()
    with get("stars.dat").open() as f:
        for line in f:
            found=[name for gaia,name in names.items() if gaia == line[210:238].strip().split(" ")[-1]]
            if not found:
                continue
            counts["identified"]+=1
            if float(line[421:424])==0:
                counts["unambiguous"]+=1
                assert len(found)==1 and line[:10] not in matched
                matched[line[:10]]=found[0]
    rows = []
    with get("radio.dat").open() as f:
        for i,line in enumerate(f,1):
            ident=line[:10]
            if ident not in matched or line[552:571].strip()!="ASKAP":
                continue
            counts["ASKAP"]+=1
            name=matched[ident]
            kind=line[473:491].strip().lower()
            date=line[256:279].strip()
            if not date or not line[354:362].strip() or kind not in (
                    "detection","aegean detection","aegean upper limit","vaster"):
                counts["no_I_or_time"]+=1
                continue
            I=float(line[354:362])
            rms=max(float(line[k:k+6].strip() or 0) for k in (572,579))
            sI=max(rms,float(line[363:373].strip() or 0))
            if kind=="aegean upper limit":
                sI=max(sI,I/3)
                upper=10*sI
            else:
                upper=I+5*sI
            if sI<=0 or upper<=0:
                counts["bad_I"]+=1
                continue
            Vlow=0.
            if line[492:510].strip().lower().endswith("detection") and line[511:518].strip():
                counts["V"]+=1
                sV=max(rms,float(line[519:531].strip() or 0))
                if sV>0:
                    Vlow=max(0.,abs(float(line[511:518]))-5*sV-0.08*upper)
                if Vlow>=upper:
                    counts["bad_V"]+=1
                    continue
            freq=float(line[346:353])
            assert 0<freq<3000
            counts["kept"]+=1
            rows.append(dict(name=name,id=ident,index=i,date=datetime.fromisoformat(date),
                             MHz=freq,kind=kind,I=I,sI=sI,upper=upper,Vlow=Vlow))
    print(counts)
    return rows


def pair(data,values):
    # Smallest multiplier large enough that no two dates seven days apart
    # have a strictly tighter limit. Same date in two bands counts at most once.
    ranking=sorted(range(len(values)),key=values.__getitem__)
    seen=[]
    for j in ranking:
        for k in seen:
            if abs((data[k]["date"]-data[j]["date"]).total_seconds()) >= 7*86400:
                return k,j
        seen.append(j)
    return None


def limits(data,star):
    vlass=float(star["vlass_mJy"])
    out=dict(name=star["name"],control=star["control"],mJy=vlass,n=len(data))
    if not data:
        return out,[]
    out["vaster"]=sum(r["kind"]=="vaster" for r in data)
    out["limits"]=sum(r["kind"]=="aegean upper limit" for r in data)
    out["detection"]=len(data)-out["limits"]-out["vaster"]
    out["Vhelps"]=sum(r["Vlow"]>0 for r in data)
    pair_rows=[]
    for col,slope,scale,subtract in [("flat",0,.8,False),("V",0,.8,True),("fall",-.7,.8,False),
                                     ("rise",2,.8,False),("weak_gain",0,.6,False),
                                     ("min_index",0,.8,False),("without_vaster",0,.8,False)]:
        section=[r for r in data if r["kind"]!="vaster" or col!="without_vaster"]
        weights=[(r["upper"]-subtract*r["Vlow"])/(vlass*scale*(r["MHz"]/3000)**slope)
                 for r in section]
        if col=="flat":
            out["single_flat"]=min(weights)
        if col=="min_index":
            weights=[-math.log(w/.5)/math.log(r["MHz"]/3000) for w,r in zip(weights,section)]
        match=pair(section,weights)
        if match:
            out[col]=weights[match[1]]*(-1 if col=="min_index" else 1)
            if col=="flat":
                for j in match:
                    pair_rows.append(dict(section[j],fraction=weights[j]))
    return out,pair_rows


def store(name,rows):
    with open(name+".csv","w") as f:
        keys=list(dict.fromkeys(k for row in rows for k in row))
        w=csv.DictWriter(f,fieldnames=keys,lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k:f"{v:.8g}" if isinstance(v,float) else v for k,v in row.items()})


def run():
    with open("../cold/stars.csv") as f:
        stars=list(csv.DictReader(f))
    radio=extract(stars)
    out,detail=[],[]
    for s in stars:
        summary,pairs=limits([r for r in radio if r["name"]==s["name"]],s)
        out.append(summary)
        detail.extend(pairs)
    store("limits",out)
    store("pairs",detail)
    for k in ("single_flat","flat","V","fall","rise","weak_gain","without_vaster"):
        selected=[r for r in out if k in r and r["control"]=="0"]
        print(k,len(selected),sum(r[k]<.5 for r in selected),sum(r[k]<.25 for r in selected))
    for r in out:
        if r.get("flat",1)<.5:
            print(r)


if __name__=="__main__":
    run()
