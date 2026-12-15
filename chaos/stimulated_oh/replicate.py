"""A disjoint, prospectively screened repetition of the same acquisition."""
from concurrent.futures import ThreadPoolExecutor
import json
import sys
import time
import numpy as np
from parkes import ROOT,read,write,index,metadata,download,digest
from measure import CENTRES,locked,collect,reduce,toggle

NEW_IDS=[2503441,2503450,2504386,2504389,2537197,2537203,2548443,2548446]
DATES=("2022-05-08","2022-06-15","2022-12-16","2023-03-13")


def records():
    _,pool=index()
    result=[]
    for epoch,date in zip("DEFG",DATES):
        rows=sorted([r for r in pool if r["projid"]=="PX500" and r["obs_mode"]=="PSR" and
                     r["src_name"]=="J1644-4559" and int(r["obs_length"])>=575000 and
                     r["date_obs"].startswith(date)],key=lambda r:r["date_obs"])[:2]
        for r in rows:
            rec=metadata(r,0)
            rec["epoch"]=epoch
            result.append(rec)
    assert [int(r["id"]) for r in result]==NEW_IDS
    return result


def frozen(create=False):
    locked()
    path=ROOT/"replication_lock.json"
    d={k:digest((ROOT/k).read_bytes().replace(b"\r\n",b"\n")) for k in
       ("test_lock.json","gains.csv","scans.csv","modulation.csv","replication.md",
        "measure.py","replicate.py","new_observations.csv")}
    if create and not path.exists():
        path.write_text(json.dumps(d,indent=2)+"\n",encoding="utf-8")
    assert json.loads(path.read_bytes())==d


def tables(z,rows):
    scans=[]
    groups={}
    passed=[]
    for i,r in enumerate(rows):
        mask=abs(z["v"][i])>=8
        rms=float(np.std(z["off_spectrum"][i,mask]))
        if rms<=.15:
            passed.append(i)
            groups.setdefault(r["epoch"],[]).append(i)
        scans.append(dict(id=r["id"],epoch=r["epoch"],start_bin=z["gate"][i],side_rms=rms,
                          accepted=int(rms<=.15),**reduce(z,[i],r["id"])))
    assert passed
    groups["screened"]=passed
    groups["all"]=list(range(8))
    gains=[reduce(z,ix,key) for key,ix in groups.items()]
    checks=[dict(group=key,offset_kms=c,excess=z["gain"][ix,:,j].mean(),
                 half_cycle=z["comparison"][ix,:,j].mean()) for key,ix in groups.items()
            for j,c in enumerate(CENTRES)]
    mods=[toggle(z,ix,key,m) for key,ix in groups.items() for m in (0.,.01,.1,1.)]
    return {"new_scans.csv":scans,"new_gains.csv":gains,"new_controls.csv":checks,"new_modulation.csv":mods}


if __name__=="__main__":
    if sys.argv[1]=="fetch":
        if not (ROOT/"new_observations.csv").exists():
            write("new_observations.csv",records())
        frozen(True)
        with ThreadPoolExecutor(6) as pool:
            result=[]
            for r in read("new_observations.csv"):
                then=time.time()
                result+=download(r,pool)
                print(r["epoch"],r["id"],len(result),round(time.time()-then,1),"seconds",flush=True)
            write("new_ranges.csv",result)
    else:
        frozen()
        rows=read("new_observations.csv")
        z=collect(rows)
        np.savez_compressed(ROOT/"new_folds.npz",**z)
        for name,table in tables(z,rows).items():
            write(name,table)
